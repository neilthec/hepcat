// Build with cmake --build BUILD --target test_four_point_sewing
// From the HEPCAT root, run BUILD/test_four_point_sewing . [--seed-models DIR] [--catalog]
// For a signed comparison use BUILD/test_four_point_sewing . --validate W+ W- h h h h h
// The direct candidate is frozen before any higher-point comparison data are used.
#include "hepcat.hpp"
#include "high_energy_chart.hpp"
#include "pole_fit.hpp"
#include "../SM-6-point/restricted-sewing.hpp"
#include "validation_color.hpp"
#include "validation_inventory.hpp"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>

namespace {
using namespace hepcat;
using legs = std::vector<std::string>;

generation::matched_vertices calibrate(const std::filesystem::path& dir, const model& elementary,
                                        bool restricted, bool omission) {
    if (!restricted) {
        if (!sm_seeds::elementary_only(elementary))
            throw std::runtime_error("Model 1 must include the hhhh interaction");
        auto sewing = make_sewing_model(elementary);
        if (sewing.inputs != std::vector<legs>{legs(4, "h")} || sewing.blocks.corrections != 9)
            throw std::runtime_error("Only the SM cubic interactions and hhhh are required");
        return std::move(sewing.blocks);
    }
    if (!omission) return sm_seeds::prepare(elementary, dir).blocks;
    // Only this negative control removes one row from the original fit.
    sm_seeds::verify_multiplicity(elementary, 3, 71);
    const model four(dir, 2, "SM");
    sm_seeds::verify_multiplicity(four, 4, 8);
    auto legacy = generation::match_vector_blocks(elementary, four);
    if (!legacy || legacy->corrections != 8)
        throw std::runtime_error("Expected eight four-point matches in the omission test");
    return std::move(*legacy);
}

struct signed_mismatch : std::runtime_error {
    using std::runtime_error::runtime_error;
};

void compare(const generation::matched_vertices& blocks, const model& reference, const legs& process) {
    std::size_t trees = 0;
    const auto candidate = generation::sew_matched_trees(blocks, process, trees);
    const auto target = reference.retrieve_amplitude(process);
    Algebra a;
    std::vector<Id> masses;
    std::vector<int> colors;
    for (const auto& name : process) {
        const auto& p = reference.particle(name);
        masses.push_back(a.parse(p.mass));
        colors.push_back(p.color == 3 && name == p.antiname ? -3 : p.color);
    }
    a.setKinematics(masses, {});
    const Id f = validation_detail::import_expression(a, candidate);
    const Id g = validation_detail::import_expression(a, target);
    // A vanishing tree inventory gives the literal zero for the all-alike
    // five-gluon helicities. A constant equality needs no kinematic chart.
    if (f == g) return;
    validation_detail::fundamental_color_projections projection(a, colors);
    const auto pairs = projection.independent_components({f, g});
    const auto points = pole_fit::model_points(a, blocks.vertices, {f,g}, {175,187});
    if (points.empty() || pairs.empty()) throw std::runtime_error("no comparison points");
    for (const auto& point : points) {
        unsigned accepted = 0;
        for (unsigned j = 0; j < 32 && accepted < 2; ++j) try {
            if (!equal_at_external_point(a, pairs, 34231+j, point))
                throw signed_mismatch("signed mismatch at draw " + std::to_string(34231+j));
            ++accepted;
        } catch (const residue_singular&) {}
        if (accepted < 2) throw std::runtime_error("singular charts");
    }
}

void check_gauge_subtrees(const std::filesystem::path& root, const model& elementary,
                          const generation::matched_vertices& blocks) {
    std::size_t trees = 0;
    for (const auto& lone : {"G.+", "G.-"}) {
        legs p(6, std::string(lone) == "G.+" ? "G.-" : "G.+");
        p[2] = lone;
        if (generation::sew_matched_trees(blocks, p, trees).str() != "0")
            throw std::runtime_error("Expected exact zero for a single unlike gauge helicity");
    }
    const model reference(root / "tests/reference-models/calchep", 1, "Feynman");
    validation_options options;
    options.seed = 961835;
    options.points = 64;
    options.workers = 1;
    const auto check = [&](const legs& p, bool explicit_trees = false) {
        const auto candidate = explicit_trees ? generation::sew_matched_trees_explicit(blocks, p, trees)
                                              : generation::sew_matched_trees(blocks, p, trees);
        amplitude audit(p, elementary);
        audit.set_feynman_model(reference);
        const auto row = audit.screen_feynman(candidate, options);
        if (row.status != check_outcome::pass || row.compared != options.points ||
            !row.nonzero || row.failures)
            throw std::runtime_error("Independent subtree signed check failed for " +
                                     std::accumulate(p.begin(),p.end(),std::string{}) +
                                     (explicit_trees ? " (explicit) " : " (batched) ") +
                                     std::to_string(row.failures) + "/" + std::to_string(row.compared) +
                                     " mismatches. " + row.detail);
    };
    // Include separated gluon subtrees, an independent vector exchange,
    // two simultaneous contacts, and two contacts sharing a photon.
    for (const auto& p : std::vector<legs>{
            {"h","h","h","h"},
            {"h","h","W+","W-"},
            {"h","h","Z","Z"},
            {"W+","W-","h","h","h","h"},
            {"Z","Z","h","h","h","h"},
            {"c","C","G.+","G.+","G.-","G.-"},
            {"e","E","G.+","G.-","b","B"},
            {"t","B","Z","G.+","G.-","W-"},
            {"A.-","A.+","A.+","A.-","W+","W-"},
            {"d","D","A.+","A.-","W+","W-"},
            {"Z","Z","W+","W+","W-","W-"}})
        check(p);

    // A three-gluon current on the quark line must leave the disjoint
    // WWZA or WWAA contact available. Like-helicity photons provide a
    // control since their continuation already includes the local term.
    options.seed = 20261218;
    options.points = 32;
    const legs mixed{"u","D","W-","Z","A.+","G.+","G.+"};
    check(mixed);
    check(mixed, true);
    check({"u","D","W-","A.+","A.-","G.+","G.-"});
    check({"u","D","W-","A.+","A.+","G.+","G.-"});

    // Both neutral legs of WWZA are internal. The photon connects to
    // the quark line and the Z to the neutrino pair.
    options.seed = 20261219;
    check({"u","U","G.+","G.-","W+","W-","ne","Ne"});
}

int validate(const std::filesystem::path& root, const model& elementary,
             const generation::matched_vertices& blocks, const legs& process) {
    using clock = std::chrono::steady_clock;
    const auto start = clock::now();
    std::size_t trees = 0;
    const auto candidate = generation::sew_matched_trees(blocks, process, trees);
    std::cout << "Direct sewing took " << std::chrono::duration<double>(clock::now()-start).count()
              << " s for " << trees << (trees == 1 ? " tree" : " trees") << " and "
              << candidate.leaf_count() << " leaves.\n";
    // Read the independent lower-amplitude table only after sewing. The
    // complete SM catalog currently extends through six external legs.
    if (process.size() > 7)
        throw std::invalid_argument("Full residue validation needs a complete lower-point catalog");
    const model lower(root / "models", 2, "SM", process.size()-1);
    if (std::none_of(lower.vertices().begin(), lower.vertices().end(), [&](const auto& v) {
            return v.legs.size() == process.size()-1;
        }))
        throw std::runtime_error("Missing lower-point SM model parts");
    std::set<std::pair<std::vector<int>,std::string>> expected;
    for (const auto& cut : validation_detail::model_channel_shells(lower, process))
        expected.emplace(cut.legs, cut.mass);
    amplitude audit(process, elementary, lower);
    audit.set_feynman_model(model(root / "tests/reference-models/calchep", 1, "Feynman"));
    validation_options options;
    options.points = 100000;
    options.seed = 671351;
    options.workers = 4;
    std::cout << "Validation seed " << *options.seed << '\n';
    const auto result = audit.validate(candidate, options);
    std::size_t poles = 0;
    for (const auto& row : result.checks) {
        poles += row.kind == "Physical" && row.status == check_outcome::pass && row.samples;
        if (row.status != check_outcome::pass) std::cout << row.label << "  " << row.detail << '\n';
    }
    std::cout << poles << " physical residues passed.\n";
    bool signed_pass = false;
    for (const auto& row : result.numerical) {
        std::cout << row.kind << "  " << row.compared << " samples, " << row.failures
                  << " mismatches, maximum relative error " << row.max_relative_error << '\n';
        if (row.replays)
            std::cout << "Precision replays " << row.replays << ", maximum replay relative error "
                      << row.max_replay_relative_error << '\n';
        if (row.first_raw_outlier_seed)
            std::cout << "First raw outlier seed " << *row.first_raw_outlier_seed << '\n';
        if (row.first_failure_seed)
            std::cout << "First failure seed " << *row.first_failure_seed << '\n';
        if (row.kind == "Feynman" && row.compared == options.points && row.status == check_outcome::pass)
            signed_pass = true;
    }
    // A candidate can also have extra poles with a required zero residue.
    if (poles < expected.size()) throw std::runtime_error("Incomplete physical residue checks");
    return !(signed_pass && result.passed());
}
} // namespace

int main(int argc, char** argv) try {
    if (argc < 2) throw std::invalid_argument("Pass the HEPCAT root directory");
    std::cout << std::unitbuf;
    const std::filesystem::path root(argv[1]);
    legs args(argv+2, argv+argc);
    auto inputs = root / "models";
    const bool restricted = args.size() >= 2 && args[0] == "--seed-models";
    if (restricted) {
        inputs = args[1];
        args.erase(args.begin(), args.begin()+2);
    }
    const model elementary(inputs, 1, "SM");
    const bool omission = restricted && (args.size()==6 || args.size()==7) && args.front()=="--omission-control";
    const auto blocks = calibrate(inputs, elementary, restricted, omission);
    std::cout << "Prepared " << blocks.corrections << " local terms at four points, including "
              << blocks.open_contacts.size() << " with open electroweak polarizations.\n";
    for (const auto& [family,weight] : blocks.adjoint_contacts)
        std::cout << "Four-point adjoint contact for " << family << " has relative weight " << weight << ".\n";
    if (omission) {
        if (args.size() == 7) {
            const legs p(args.begin()+1,args.end());
            std::size_t trees = 0;
            const auto candidate = generation::sew_matched_trees(blocks,p,trees);
            amplitude audit(p,elementary);
            audit.set_feynman_model(model(root/"tests/reference-models/calchep",1,"Feynman"));
            validation_options options;
            options.workers = 1;
            options.points = 64;
            options.seed = 34231;
            const auto row = audit.screen_feynman(candidate,options);
            if (row.status != check_outcome::fail || !row.failures || !row.first_failure_seed)
                throw std::runtime_error("No six-point signed counterexample established: " + row.detail);
            std::cout << "First six-point mismatch at draw " << *row.first_failure_seed
                      << ", mismatches " << row.failures << '/' << row.compared << '\n';
            return 0;
        }
        const model reference(root / "models", 2, "SM", 5);
        try {
            compare(blocks, reference, legs(args.begin()+1,args.end()));
        } catch (const signed_mismatch& error) {
            std::cout << "Omission produced a " << error.what() << '\n';
            return 0;
        }
        throw std::runtime_error("Omission produced no signed counterexample for this control");
    }
    if (args.size() >= 5 && args.front() == "--validate")
        return validate(root, elementary, blocks, legs(args.begin()+1,args.end()));
    const model reference(root / "models", 2, "SM", 5);
    if (args.empty()) {
        for (const auto& p : std::vector<legs>{{"h","h","h","h","h"}, {"W+","W-","h","h","h"},
             {"Z","Z","h","h","h"}, {"A.+","A.-","W+","W-","h"}, {"W+","W-","Z","Z","h"}, {"W+","W-","W+","W-","h"},
             {"W+","W-","W+","W-","Z"}, {"e","E","W+","W-","Z"}, {"W+","W-","A.+","Z","h"},
             {"W+","W-","A.-","Z","h"}, {"A.+","A.-","A.-","W+","W-"}, {"A.+","A.+","A.-","W+","W-"},
             {"u","U","d","D","G.+"}, {"u","U","G.+","G.-","h"}, {"u","U","G.+","G.-","G.-"},
             {"G.+","G.+","G.+","G.-","G.-"}})
            compare(blocks, reference, p);
        check_gauge_subtrees(root, elementary, blocks);
        std::cout << "Signed four-point continuation tests passed.\n";
        return 0;
    }
    if (args != legs{"--catalog"})
        throw std::invalid_argument("Expected --catalog or --validate and at least four external legs");
    // Exploration, deliberately outside the default regression. Return a
    // nonzero status for every incomplete catalog, including singular charts.
    unsigned passes = 0, misses = 0;
    for (const auto& row : reference.vertices()) {
        if (row.legs.size() != 5) continue;
        for (const auto& leg : row.legs) std::cout << leg << ' ';
        try {
            compare(blocks, reference, row.legs);
            ++passes;
            std::cout << "PASS\n";
        } catch (const std::exception& error) {
            ++misses;
            std::cout << "UNRESOLVED  " << error.what() << '\n';
        }
    }
    std::cout << passes << " stored rows passed, " << misses << " unresolved.\n";
    unsigned zeros = 0;
    for (unsigned minus : {0u,1u,4u,5u}) {
        legs p(5,"G.+");
        std::fill_n(p.begin(),minus,"G.-");
        try {
            if (reference.retrieve_amplitude(p).str() != "0")
                throw std::runtime_error("expected an absent zero row");
            compare(blocks,reference,p);
            ++zeros;
        } catch (const std::exception& e) {
            std::cout << "Zero class " << minus << " negative helicities unresolved: " << e.what() << '\n';
        }
    }
    std::cout << zeros << "/4 omitted zero helicity classes passed.\n";
    return misses || !passes || zeros!=4;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
