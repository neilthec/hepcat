// hepcat-sm-nine-residues SEEDS FROZEN_DATA NEW_OUTPUT SEED WORKERS
//                        [STATE] [--samples-per-cut N]
//
// Read a frozen spinor graph and construct the factors needed to test its
// residues in a separate calculation. Neither calculation reads a catalog.
// The optional zero-based STATE selects one assignment for a targeted run.
#include "hepcat.hpp"
#include "generation_plan.hpp"
#include "validation_inventory.hpp"
#include "../SM-6-point/expression-archive.hpp"
#include "../SM-6-point/restricted-sewing.hpp"
#include "../SM-6-point/runner-output.hpp"

#include <algorithm>
#include <charconv>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace {
namespace fs = std::filesystem;
using namespace hepcat;
using legs = std::vector<std::string>;
using indices = std::vector<int>;
using ports = std::map<indices, std::set<std::string>>;

unsigned number(std::string_view text) {
    unsigned n = 0;
    const auto end = text.data() + text.size();
    const auto r = std::from_chars(text.data(), end, n);
    if (r.ec != std::errc{} || r.ptr != end) throw std::invalid_argument("Expected an unsigned integer");
    return n;
}

template<class T> std::string join(const std::vector<T>& v) {
    std::ostringstream text;
    for (std::size_t i = 0; i < v.size(); ++i) text << (i ? "," : "") << v[i];
    return text.str();
}

std::string label(const numerator_shell& cut) {
    return "PropDen[Mom[Multiparticle[" + join(cut.legs) + "]]," + cut.mass + "]";
}

// Derive the required intermediate species and helicities from the elementary
// trees, independently of which poles survive in the frozen numerator sum.
// Orient each cut toward the smaller subset, breaking ties with leg 1.
ports channels(const std::vector<generation::plan>& plans, unsigned count) {
    ports result;
    for (const auto& plan : plans)
        for (const auto& term : plan.terms)
            for (const auto& edge : term.edges) {
                const auto& side = edge.legs;
                if (side.size()*2 < count || (side.size()*2 == count && side.front() == 1)) {
                    result[side].insert(edge.particle_a);
                } else {
                    indices complement;
                    for (unsigned i = 1; i <= count; ++i)
                        if (!std::binary_search(side.begin(), side.end(), int(i))) complement.push_back(i);
                    result[complement].insert(edge.particle_b);
                }
            }
    return result;
}

struct inventory {
    std::map<std::string, numerator_shell> locations;
    std::set<legs> parents;
    std::map<std::string, std::vector<std::pair<legs, legs>>> products;
};

inventory targets(const fs::path& dir, const model& vertices, const legs& names, const ports& required) {
    std::ofstream file(dir / "splits.tsv");
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file << "label\tport\tpartner\tleft\tright\n";
    inventory result;
    for (const auto& [side, species] : required) {
        for (const auto& port : species) {
            const auto partner = vertices.antiparticle(port);
            legs left{port}, right{partner};
            for (std::size_t i = 0; i < names.size(); ++i) {
                const bool on_left = std::binary_search(side.begin(), side.end(), int(i+1));
                (on_left ? left : right).push_back(names[i]);
            }
            for (auto* parent : {&left, &right}) {
                std::sort(parent->begin(), parent->end());
                if (parent->size() > 3) result.parents.insert(*parent);
            }
            const numerator_shell cut{side, vertices.particle(port).mass};
            const auto key = label(cut);
            result.locations.emplace(key, cut);
            result.products[key].emplace_back(left, right);
            file << key << '\t' << port << '\t' << partner << '\t' << join(left) << '\t' << join(right) << '\n';
        }
    }
    file.close();
    return result;
}

bool check(const fs::path& dir, const fs::path& frozen, unsigned state, const generation::matched_vertices& blocks,
           model lower, Algebra& a, const sm_catalog::saved_expression& graph,
           const validation_options& options) {
    fs::create_directory(dir);
    const auto& names = graph.particles;
    const amp_expression candidate(a, graph.root, graph.masses);
    std::vector<Id> masses;
    for (std::size_t i = 0; i < names.size(); ++i) {
        const auto mass = a.parse(lower.particle(names[i]).mass);
        if (mass != a.parse(graph.masses[i])) throw std::invalid_argument("External mass mismatch");
        masses.push_back(mass);
    }
    a.setKinematics(std::move(masses), {});
    const auto required = channels(generation::spinor_tree_plans(blocks.vertices, names), names.size());
    const auto cuts = targets(dir, blocks.vertices, names, required);
    std::vector<numerator_shell> allowed;
    std::set<std::string> remaining;
    for (const auto& [key, location] : cuts.locations) {
        allowed.push_back(location);
        remaining.insert(key);
    }
    if (allowed.empty()) throw std::runtime_error("No physical cuts");
    const auto bad = validation_detail::nonphysical_factors(a, graph.root, allowed);
    if (!bad.empty()) throw std::runtime_error("Nonphysical denominator " + a.format(bad.front()));

    // The validation table starts with cubics only. The local hhhh term
    // belongs in the sewing blocks. An hhhh factor on a cut instead needs
    // its entire four-point amplitude, including all three exchange terms.
    std::ofstream parents(dir / "parents.tsv");
    parents.exceptions(std::ios::badbit | std::ios::failbit);
    parents << "legs\ttrees\tleaves\tzero\n";
    std::set<legs> zeros;
    for (const auto& parent : cuts.parents) {
        std::size_t trees = 0;
        const auto sub = generation::sew_matched_trees(blocks, parent, trees);
        if (!trees) throw std::runtime_error("No trees for required factor " + join(parent));
        const auto size = lower.vertices().size();
        lower = add_local_remainder(lower, parent, sub);
        if (lower.vertices().size() != size + 1) throw std::runtime_error("Duplicate lower amplitude");
        const auto& root = lower.algebra().node(lower.vertices().back().expression);
        const bool zero = !root.compound && root.head == "0";
        if (zero) zeros.insert(parent);
        parents << join(parent) << '\t' << trees << '\t' << sub.leaf_count() << '\t' << zero << std::endl;
    }
    parents.close();
    if (required != channels(generation::channel_plans(lower, names), names.size()))
        throw std::runtime_error("Missing or extra intermediate species or helicity");
    std::cout << "State " << state << ": freshly sewed " << cuts.parents.size()
              << " distinct lower amplitudes for " << allowed.size() << " pole locations." << std::endl;

    amplitude process(names, blocks.vertices, lower);
    process.generate_factorization_products(options.workers);
    std::set<std::string> generated;
    for (const auto& product : process.factorization_products())
        generated.insert(label(product.shells.at(0)));
    // The library omits literal zeros in its factorization products. Require
    // a sampled zero target if every contribution at this pole contains an
    // explicitly constructed zero. A missing row never implies a zero.
    for (const auto& [key, terms] : cuts.products) {
        if (generated.count(key)) continue;
        const bool explicit_zero = std::all_of(terms.begin(), terms.end(), [&](const auto& term) {
            return zeros.count(term.first) || zeros.count(term.second);
        });
        if (!explicit_zero) throw std::runtime_error("No signed product for " + key);
        process.add_factorization_product("0", cuts.locations.at(key));
    }
    std::cout << "Testing residues, high energy and finiteness for state " << state << std::endl;
    const auto report = process.validate(candidate, options);
    sm_six::save_checks(dir, report);
    bool ok = report.passed();
    std::set<std::string> fixed{"Reference", "HighEnergy", "Spurious"};
    for (const auto& row : report.checks) {
        if (row.kind == "Physical") {
            if (row.samples < options.samples_per_cut || !remaining.erase(row.label) ||
                row.detail.find("Agrees with the signed sewn product") != 0) ok = false;
        } else if (!fixed.erase(row.kind) || (row.kind == "HighEnergy" && !row.samples)) ok = false;
        if (row.status != check_outcome::pass) std::cerr << row.label << " " << row.detail << '\n';
    }
    ok &= fixed.empty() && remaining.empty() && report.numerical.size() == 1 &&
          report.numerical.front().kind == "FiniteAmplitude";
    std::ofstream audit(dir / "audit.tsv");
    audit.exceptions(std::ios::badbit | std::ios::failbit);
    std::size_t contributions = 0;
    for (const auto& [_, species] : required) contributions += species.size();
    audit << "state\tlegs\tseed\tsamples_per_cut\tallowed_poles\tparents\tcontributions\tnonphysical\tskipped\tstatus\tfrozen\tbytes\n"
          << state << '\t' << join(names) << '\t' << *options.seed << '\t' << options.samples_per_cut
          << '\t' << allowed.size() << '\t' << cuts.parents.size() << '\t' << contributions << '\t' << bad.size() << '\t'
          << report.skipped_residues.size() << '\t' << (ok ? "PASS" : "REVIEW")
          << '\t' << fs::canonical(frozen).string() << '\t' << fs::file_size(frozen) << '\n';
    audit.close();
    std::cout << "State " << state << (ok ? " PASS" : " REVIEW") << std::endl;
    return ok;
}
} // namespace

int main(int argc, char** argv) try {
    if (argc < 6) throw std::invalid_argument("Expected SEEDS FROZEN_DATA NEW_OUTPUT SEED WORKERS [STATE]");
    const fs::path seeds = argv[1], input = fs::path(argv[2]) / "expressions", output = argv[3];
    validation_options options;
    options.points = 100000;
    options.seed = number(argv[4]);
    options.workers = number(argv[5]);
    options.samples_per_cut = 4;
    std::optional<unsigned> selected;
    for (int i = 6; i < argc; ++i) {
        const std::string_view arg(argv[i]);
        if (arg == "--samples-per-cut" && i + 1 < argc) options.samples_per_cut = number(argv[++i]);
        else if (!selected) selected = number(arg);
        else throw std::invalid_argument("Unexpected option");
    }
    if (!options.workers || options.samples_per_cut < 4)
        throw std::invalid_argument("Use positive workers and at least four samples per cut");

    std::ifstream status(input.parent_path() / "status");
    std::string line;
    if (!std::getline(status, line) || line != "FROZEN")
        throw std::invalid_argument("Expected a completed freeze-only run");
    const auto manifest = input.parent_path() / "sewing-inputs.json";
    std::ifstream saved(manifest), active(seeds / "sewing-inputs.json");
    if (!saved || !active || !fs::file_size(manifest) ||
        !std::equal(std::istreambuf_iterator<char>(saved), {}, std::istreambuf_iterator<char>(active), {}))
        throw std::invalid_argument("Sewing inputs differ from the frozen run");
    const model elementary(seeds, 1, "SM"), cubic(seeds, 1, "SM", 3);
    if (!sm_seeds::elementary_only(elementary)) throw std::invalid_argument("Missing hhhh vertex");
    const auto sewing = sm_seeds::prepare(elementary, seeds);
    sm_seeds::verify_multiplicity(cubic, 3, 71);
    std::set<unsigned> states;
    if (selected) states.insert(*selected);
    else for (const auto& entry : fs::directory_iterator(input))
        if (entry.path().extension() == ".expr") states.insert(number(entry.path().stem().string()));
    if (states.empty() || !fs::create_directories(output))
        throw std::invalid_argument("Use a nonempty input and a fresh output directory");
    legs family;
    bool ok = true;
    for (auto state : states) {
        const auto file = input / (std::to_string(state) + ".expr");
        Algebra a;
        std::ifstream stream(file);
        const auto graph = sm_catalog::read_expression(stream, a);
        if (graph.particles.size() != 9) throw std::invalid_argument("Wrong archive multiplicity");
        auto names = graph.particles;
        unsigned count = 1, mask = 0;
        for (auto& name : names) {
            const auto& p = elementary.particle(name);
            if (p.spin2 != 2 || p.mass != "0") continue;
            const auto suffix = name.substr(name.size() - 2);
            if (suffix == ".-") mask |= count;
            else if (suffix != ".+") throw std::invalid_argument("Unlabeled massless vector");
            name.resize(name.size() - 2);
            count *= 2;
        }
        if (family.empty()) family = names;
        if (names != family || mask != state || (!selected && states.size() != count))
            throw std::invalid_argument("Missing or mismatched helicity states");
        std::cout << "Checking " << file.string() << std::endl;
        ok &= check(output / std::to_string(state), file, state, sewing.blocks, cubic, a, graph, options);
    }
    return ok ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 2;
}
