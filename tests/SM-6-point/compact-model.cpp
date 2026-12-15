// Compare two complete SM catalogs through five points, without constructing
// diagrams. Build with the HEPCAT include directory and link to hepcat_reduce,
// gmpxx, gmp and pthread. This program never writes either catalog.
//
// compact-model CURRENT/models PREVIOUS/models [SHARD SHARDS] > decisions.tsv
// Shards start at zero. Only "previous" authorizes copying the entire earlier
// row into the current file, leaving the current sewing header unchanged.
#include "model.hpp"
#include "reduce.hpp"

#include <algorithm>
#include <charconv>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <stdexcept>
#include <string_view>

namespace {
using namespace hepcat;
using legs = std::vector<std::string>;
using index = std::map<legs, const model_vertex*>;

std::string labels(const legs& particles) {
    std::string result;
    for (const auto& leg : particles) result += (result.empty() ? "" : ",") + leg;
    return result;
}

legs key(legs particles) {
    std::sort(particles.begin(), particles.end());
    return particles;
}

index catalog(const model& m) {
    if (m.is_feynman()) throw std::invalid_argument("Expected an amplitude catalog");
    index rows;
    for (const auto& v : m.vertices()) {
        if (v.legs.size() < 4 || v.legs.size() > 5) continue;
        if (!rows.emplace(key(v.legs), &v).second)
            throw std::invalid_argument("Ambiguous particle multiset: " + labels(v.legs));
    }
    if (rows.empty()) throw std::invalid_argument("No four- or five-point rows");
    return rows;
}

std::string contents(const std::filesystem::path& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("Could not read " + path.string());
    return {std::istreambuf_iterator<char>(f), {}};
}

struct size {
    std::optional<std::size_t> score, leaves, nonphysical;
    void measure(const model& m, const legs& p, const amp_expression& e) {
        nonphysical = m.nonphysical_denominators(p, e).size();
        leaves = e.leaf_count();
        // As in physical-sewing.cpp, avoid unbounded expansion for scoring.
        if (*leaves <= 100000) {
            try { score = e.complexity(); }
            catch (const std::length_error&) {}
        }
    }
};

struct result {
    size current, prior;
    std::uint64_t seed;
    std::size_t compared = 0;
    std::string decision = "review", detail;

    void compare(const model& now, const model& old, const model_vertex& row, const model_vertex& other) {
        const auto& p = row.legs;
        if (row.pending_constructive_derivation || other.pending_constructive_derivation) {
            detail = "Pending derivation";
            return;
        }
        const auto a = now.retrieve_amplitude(p);
        const auto b = old.retrieve_amplitude(p); // relabel to the current ordering
        current.measure(now, p, a);
        prior.measure(now, p, b); // check both against the destination catalog
        if (p != other.legs) {
            detail = "Different leg order, cannot substitute the raw row";
            return;
        }
        if (*prior.nonphysical) {
            if (!*current.nonphysical) decision = "current";
            detail = "Previous row has nonphysical denominators";
            return;
        }
        const bool scores = current.score && prior.score;
        const bool smaller = scores && current.score != prior.score ? prior.score < current.score
                                                                   : prior.leaves < current.leaves;
        if (!smaller && !*current.nonphysical) {
            decision = "current";
            detail = scores ? "No improvement" : "No improvement by leaf count";
            return;
        }

        // Preserve relations among model functions, masses and couplings at
        // each parameter point. An unbound CW, SW, MW and MZ are independent
        // in a generic expression-only check.
        identity_check_options check;
        Algebra arena;
        for (const auto& leg : p) {
            const auto& part = now.particle(leg);
            check.color_representations.push_back(part.color == 3 && part.antiname == leg ? -3 : part.color);
            arena.parse(part.mass);
        }
        validation_detail::import_expression(arena, a);
        validation_detail::import_expression(arena, b);
        std::vector<std::string> active;
        for (Id id = 0; id < arena.size(); ++id)
            if (arena.node(id).head == "ModelParameter") active.push_back(arena.format(id));
        auto points = now.high_energy_parameter_points(active, static_cast<unsigned>(seed));
        if (active.empty()) points.emplace_back();
        if (points.empty()) throw std::runtime_error("No usable model parameters");
        for (std::size_t i = 0; i < points.size(); ++i) {
            check.parameters.clear();
            for (const auto& [name, literal] : points[i]) {
                mpq_class value;
                if (!arena.number(arena.parse(literal), value))
                    throw std::runtime_error("Non-rational model binding for " + name);
                check.parameters.emplace(name, value.get_str());
            }
            if (check.parameters.size() != active.size()) throw std::runtime_error("Incomplete model bindings");
            check.samples = 64 / points.size() + (i < 64 % points.size());
            check.seed = seed + 2048 * i;
            const auto probe = a.check_identity(b, check);
            compared += probe.compared;
            if (!probe.passed() || probe.compared != check.samples) {
                detail = "Parameter variant " + std::to_string(seed + i) + ": " + probe.detail;
                if (probe.failing_sample) detail += " at " + std::to_string(*probe.failing_sample);
                return;
            }
        }
        if (compared != 64) throw std::runtime_error("Incomplete signed comparison");
        decision = "previous";
        detail = *current.nonphysical ? "Restores physical poles" :
                 scores ? "Smaller by complexity then leaves" : "Smaller by leaf count";
    }

    void emit(const legs& p, const legs& earlier) {
        for (auto& c : detail) if (c == '\t' || c == '\r' || c == '\n') c = ' ';
        std::cout << labels(p) << '\t' << labels(earlier);
        for (auto x : {current.score, prior.score, current.leaves, prior.leaves,
                       current.nonphysical, prior.nonphysical})
            std::cout << '\t' << (x ? std::to_string(*x) : "");
        std::cout << '\t' << seed << '\t' << compared << '\t' << decision << '\t' << detail << std::endl;
    }
};

unsigned argument(std::string_view s) {
    unsigned value;
    auto end = s.data() + s.size();
    auto parsed = std::from_chars(s.data(), end, value);
    if (parsed.ec != std::errc{} || parsed.ptr != end) throw std::invalid_argument("Invalid shard argument");
    return value;
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 3 && argc != 5)
        throw std::invalid_argument("usage: compact-model CURRENT/models PREVIOUS/models [SHARD SHARDS]");
    const unsigned shard = argc == 5 ? argument(argv[3]) : 0;
    const unsigned shards = argc == 5 ? argument(argv[4]) : 1;
    if (shard >= shards) throw std::invalid_argument("Expected 0 <= SHARD < SHARDS");
    const std::filesystem::path now(argv[1]), old(argv[2]);
    for (const auto* f : {"vars2.mdl", "func2.mdl", "prtcls2.mdl", "extlib2.mdl"})
        if (contents(now / f) != contents(old / f)) throw std::invalid_argument(std::string("Different ") + f);
    const hepcat::model current(now, 2, "SM", 5), previous(old, 2, "SM", 5);
    const auto rows = catalog(current), before = catalog(previous);
    for (const auto& [k, v] : before)
        if (!rows.count(k)) throw std::invalid_argument("Row missing from current catalog: " + labels(v->legs));
    std::cout << "legs\tprevious_legs\tcurrent_score\tprevious_score\tcurrent_leaves\tprevious_leaves"
                 "\tcurrent_nonphysical\tprevious_nonphysical\tseed\tcompared\tdecision\tdetail\n";
    std::size_t ordinal = 0;
    for (const auto& v : current.vertices()) {
        if (v.legs.size() < 4 || v.legs.size() > 5) continue;
        const auto n = ordinal++;
        if (n % shards != shard) continue;
        result r;
        r.seed = 784100000ULL + n * 8192;
        auto i = before.find(key(v.legs));
        if (i == before.end()) {
            r.detail = "No previous row";
            r.emit(v.legs, {});
            continue;
        }
        try { r.compare(current, previous, v, *i->second); }
        catch (const std::exception& e) { r.detail = e.what(); }
        r.emit(v.legs, i->second->legs);
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
