// Native half of physical-model.py. Input is a list of graphs in inventory
// order. Only physical-model.py checks the campaign receipts and completeness.
// Never replace a model using the intermediate rows from this program alone.
#include "expression-archive.hpp"
#include "amp_expression.hpp"
#include "model.hpp"
#include "model_expression.hpp"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace {
using namespace hepcat;
using legs = std::vector<std::string>;

void require(bool ok, const std::string& reason) {
    if (!ok) throw std::runtime_error(reason);
}

legs signature(legs p) {
    std::sort(p.begin(), p.end());
    return p;
}

// Graphs record the original arena's node order. Rebuild the arithmetic in
// this arena to compare IDs without expanding the trees or comparing strings.
Id canonical(Algebra& a, Id root) {
    std::unordered_map<Id, Id> known;
    auto visit = [&](auto& self, Id id) -> Id {
        if (auto i = known.find(id); i != known.end()) return i->second;
        const auto& n = a.node(id);
        if (!n.compound) return id;
        auto args = n.args;
        for (auto& child : args) child = self(self, child);
        return known[id] = a.call(n.head, std::move(args));
    };
    return visit(visit, root);
}

// Keep the complete signed expression, including explicit spin kinds, masses,
// composite momenta, and internal color labels. Only arithmetic nodes are
// shared. The standard model_text renderer prints the corresponding brackets.
std::string literal(const Algebra& a, Id id) {
    const auto& n = a.node(id);
    mpq_class value;
    if (a.number(id, value))
        return value.get_den() == 1 ? value.get_str() : "(" + value.get_str() + ")";
    if (n.head == "ModelParameter") {
        require(n.args.size() == 3 && a.node(n.args[1]).head == "\"SM\"" &&
                a.node(n.args[2]).head == "\"Real\"", "unrecognized model parameter");
        const auto& s = a.node(n.args[0]).head;
        return s.substr(1, s.size() - 2);
    }
    if (n.head == "System`I") return "I";
    if (!n.compound) return n.head;
    if (n.head == "Spinor")
        require(n.args.size() == 3 && (a.node(n.args[0]).head == "\"Spin\"" ||
                a.node(n.args[0]).head == "\"Helicity\""), "uncontracted or reference spinor");
    const bool add = n.head == "Plus";
    std::string head = n.head.substr(n.head.find_last_of('`') + 1);
    if (head == "colorInternalIndex") head = "ColorInternalIndex";
    std::string text = add ? "(" : head + "[";
    for (std::size_t i = 0; i < n.args.size(); ++i) {
        if (i) text += add ? '+' : ',';
        text += literal(a, n.args[i]);
    }
    return text + (add ? ')' : ']');
}

std::string encode(const Algebra& a, Id root) {
    std::unordered_map<Id, std::size_t> known;
    std::string text = "Shared[";
    auto visit = [&](auto& self, Id id) -> std::size_t {
        if (auto i = known.find(id); i != known.end()) return i->second;
        const auto& n = a.node(id);
        std::string row;
        if (n.head == "Plus" || n.head == "Times" || n.head == "Power") {
            row = n.head == "Plus" ? "+:" : n.head == "Times" ? "*:" : "^:";
            for (std::size_t i = 0; i < n.args.size(); ++i) {
                if (i) row += ',';
                row += std::to_string(self(self, n.args[i]));
            }
        } else {
            row = literal(a, id);
            require(row.find_first_of("|;\t\r\n") == std::string::npos, "invalid model delimiter");
        }
        if (!known.empty()) text += ';';
        text += row;
        const auto index = known.size() + 1;
        known.emplace(id, index);
        return index;
    };
    visit(visit, root);
    return text + ']';
}

void verify_retrieval(Algebra& a, const model& m, const sm_catalog::saved_expression& graph,
                      bool exact_order, std::uint64_t seed) {
    const auto restored = m.retrieve_amplitude(graph.particles);
    if (canonical(a, validation_detail::import_expression(a, restored)) == graph.root) return;
    require(!exact_order, "stored representative differs from original graph");
    // Distinct labeled helicities of identical vector legs can select
    // different external references and internal color indices. Verify the
    // public relabeling against every original graph at signed, coherent
    // spin/color points. A mismatch or an unsupported projection is fatal.
    identity_check_options options;
    options.seed = seed;
    options.samples = 8;
    for (const auto& p : graph.particles) {
        const auto& leg = m.particle(p);
        options.color_representations.push_back(leg.color == 3 && leg.antiname == p ? -3 : leg.color);
    }
    const auto report = amp_expression(a, graph.root, graph.masses).check_identity(restored, options);
    require(report.passed() && report.compared == options.samples,
            "signed relabeling, seed " + std::to_string(report.failing_sample.value_or(seed)) +
            " " + report.detail);
    std::cout << "Signed relabeling\t" << seed << '\t' << report.compared;
    for (auto& particle : graph.particles) std::cout << '\t' << particle;
    std::cout << '\n';
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 6 || (std::string(argv[1]) != "write" && std::string(argv[1]) != "verify"))
        throw std::invalid_argument("expected write|verify MODELS POINTS GRAPHS.tsv ROWS.mdl");
    const bool write = std::string(argv[1]) == "write";
    const auto points = std::stoul(argv[3]);
    require(points == 5 || points == 6, "invalid multiplicity");
    const model m(argv[2], 2, "SM", write ? points - 1 : points);
    std::ifstream records(argv[4]);
    require(records.is_open(), "missing graph list");
    std::ofstream out;
    if (write) {
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.open(argv[5]);
    }
    std::map<legs, legs> stored, expected;
    if (!write)
        for (const auto& v : m.vertices())
            if (v.legs.size() == points)
                require(stored.emplace(signature(v.legs), v.legs).second, "duplicate model row");

    std::string row;
    std::size_t count = 0;
    while (std::getline(records, row)) try {
        const auto tab = row.find('\t');
        require(tab != row.npos, "bad graph list");
        std::istringstream fields(row.substr(0, tab));
        legs particles;
        for (std::string p; std::getline(fields, p, ',');) particles.push_back(p);
        std::ifstream input(row.substr(tab + 1));
        Algebra a(&m.algebra());
        auto graph = sm_catalog::read_expression(input, a);
        require(graph.particles == particles && particles.size() == points, "incorrect legs");
        for (std::size_t i = 0; i < points; ++i)
            require(graph.masses[i] == m.particle(particles[i]).mass, "incorrect masses");
        graph.root = canonical(a, graph.root);
        const auto key = signature(particles);
        const bool zero = graph.root == a.integer(0);
        const bool first = expected.emplace(key, zero ? legs{} : particles).second;
        require(expected.at(key).empty() == zero, "inconsistent exact zeros");
        if (write) {
            const auto poles = m.nonphysical_denominators(particles, amp_expression(a, graph.root, graph.masses));
            if (!poles.empty()) throw std::runtime_error("nonphysical denominator " + poles.front());
            if (first && !zero) {
                for (const auto& leg : particles) out << leg << " | ";
                out << "1 | " << encode(a, graph.root) << '\n';
            }
        } else {
            verify_retrieval(a, m, graph, first || zero, 6548000 + count * 16);
        }
        ++count;
    } catch (const std::exception& e) {
        throw std::runtime_error(row + " " + e.what());
    }
    require(count && !records.bad(), "empty or unreadable graph list");
    if (write) out.close();
    for (auto i = expected.begin(); i != expected.end();)
        if (i->second.empty()) i = expected.erase(i);
        else ++i;
    require(write || stored == expected, "wrong nonzero model inventory or ordering");
    std::cout << count << " labeled graphs, " << expected.size() << " nonzero representatives "
              << (write ? "encoded" : "verified") << "\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
