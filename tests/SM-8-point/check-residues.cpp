// Check the denominators and available residues of frozen eight-point amplitudes.
// hepcat-sm-eight-residues MODELS FROZEN_DATA NEW_OUTPUT SEED WORKERS [STATE]
//                        [--samples-per-cut N] [--poles-only]
// Supply the SM models directory containing the complete six-point parts.
// No seven-point table is loaded, even if a newer model contains one.
#include "hepcat.hpp"
#include "adjoint_mhv.hpp"
#include "validation_inventory.hpp"
#include "../SM-6-point/expression-archive.hpp"
#include "../construction-progress.hpp"

#include <algorithm>
#include <charconv>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace {
using namespace hepcat;
namespace fs = std::filesystem;

unsigned number(std::string_view token) {
    unsigned n = 0;
    const auto end = token.data() + token.size();
    const auto result = std::from_chars(token.data(), end, n);
    if (result.ec != std::errc{} || result.ptr != end) throw std::invalid_argument("Expected an unsigned integer");
    return n;
}

std::string label(const numerator_shell& cut) {
    std::ostringstream out;
    out << "PropDen[Mom[Multiparticle[";
    for (std::size_t i = 0; i < cut.legs.size(); ++i) out << (i ? "," : "") << cut.legs[i];
    out << "]]," << cut.mass << "]";
    return out.str();
}

std::string field(std::string text) {
    for (auto& c : text) if (c == '\t' || c == '\n' || c == '\r') c = ' ';
    return text;
}

// A missing catalog row is not evidence for a zero. Require the exact
// minimal gauge match, including both cubic orientations and the contact.
// sew_adjoint_mhv also rules out any vertex with one foreign leg, so this
// side cannot exchange a different species at the same mass.
bool zero_product(const generation::matched_vertices& blocks, const model& lower,
                  const std::vector<std::string>& particles, const numerator_shell& cut) {
    if (cut.legs.size() < 3 || cut.mass != "0") return false;
    for (bool complement : {false, true}) {
        std::vector<std::string> side;
        for (int i = 1; i <= int(particles.size()); ++i)
            if (std::binary_search(cut.legs.begin(), cut.legs.end(), i) != complement)
                side.push_back(particles[i - 1]);
        const auto& p = blocks.vertices.particle(side.front());
        if (p.name == p.antiname || !blocks.adjoint_contacts.count(p.name)) continue;
        bool proven = true;
        for (const auto& port : {p.name, p.antiname}) {
            side.push_back(port);
            const auto part = generation::sew_adjoint_mhv(blocks, side);
            if (!part || part->str() != "0" ||
                std::any_of(lower.vertices().begin(), lower.vertices().end(), [&](const auto& row) {
                    return row.legs.size() == side.size() &&
                        std::is_permutation(side.begin(), side.end(), row.legs.begin());
                })) proven = false;
            side.pop_back();
            if (!proven) break;
        }
        if (proven) return true;
    }
    return false;
}

// When a zero lower product and its denominator are both absent the
// ordinary residue inventory has no entry. Put the certified zero target
// through exactly the same cut charts and color projections as other cuts.
void check_zeros(std::vector<builtin_check>& checks, const std::vector<numerator_shell>& allowed,
                 const sewing_model& sewing, const model& lower, const Algebra& a,
                 const sm_catalog::saved_expression& graph, const amp_expression& candidate,
                 const validation_options& options) {
    std::set<std::string> present, targets;
    for (const auto& row : checks) present.insert(row.label);
    amplitude zeros(graph.masses);
    std::vector<numerator_shell> other;
    for (const auto& cut : allowed) {
        if (!present.count(label(cut)) && zero_product(sewing.blocks, lower, graph.particles, cut)) {
            zeros.add_factorization_product("0", cut);
            targets.insert(label(cut));
        } else other.push_back(cut);
    }
    if (targets.empty()) return;
    std::vector<int> colors;
    for (const auto& leg : graph.particles) {
        const auto& p = lower.particle(leg);
        colors.push_back(p.color == 3 && leg == p.antiname ? -3 : p.color);
    }
    std::vector<std::string> active;
    for (Id i = 0; i < a.size(); ++i)
        if (a.node(i).head == "ModelParameter") active.push_back(a.format(i));
    const auto points = lower.high_energy_parameter_points(active);
    auto rows = validation_detail::sewing_builtin_checks(zeros, candidate, 4 - int(graph.particles.size()),
        points, options.samples_per_cut, options.energy_directions, *options.seed, colors,
        options.workers, other, true);
    for (auto& row : rows) {
        if (row.kind == "Reference" && row.status == check_outcome::pass) continue;
        if (row.kind != "Physical" || !targets.erase(row.label))
            throw std::runtime_error("Unexpected zero-product check: " + row.label + " " + row.detail);
        if (row.status == check_outcome::pass) {
            if (row.samples < options.samples_per_cut * std::max<std::size_t>(1, points.size()))
                throw std::runtime_error("Incomplete zero-product sampling");
            row.kind = "Spurious";
            row.detail = "Vanishing residue on an unlisted channel. Both intermediate helicities "
                         "give exact zero in the matched minimal adjoint sector. " + row.detail;
        }
        checks.push_back(std::move(row));
    }
    if (!targets.empty()) throw std::runtime_error("Missing zero-product check");
}

// Canonical channel labels count a split and its complement only once.
// At eight points a split of two external legs from six requires a three-
// and a seven-point amplitude. A 3|5 or 4|4 split needs at most six points.
bool check(const fs::path& dir, unsigned state, const sewing_model& sewing, const model& lower, Algebra& a,
           const sm_catalog::saved_expression& graph, const validation_options& options, bool poles_only) {
    std::vector<Id> masses;
    for (std::size_t i = 0; i < graph.particles.size(); ++i) {
        const auto mass = a.parse(lower.particle(graph.particles[i]).mass);
        if (mass != a.parse(graph.masses[i])) throw std::invalid_argument("Inconsistent external masses");
        masses.push_back(mass);
    }
    a.setKinematics(std::move(masses), {});
    const auto allowed = validation_detail::sewing_channel_shells(sewing.blocks.vertices, graph.particles);
    const auto bad = validation_detail::nonphysical_factors(a, graph.root, allowed);
    std::set<std::string> available, unavailable;
    for (const auto& cut : allowed)
        (cut.legs.size() == 2 ? unavailable : available).insert(label(cut));

    fs::create_directory(dir);
    // Keep a denominator inventory independent of the sampled comparison
    // rows, so split runs can also be audited after they finish.
    std::ofstream inventory(dir / "allowed.tsv");
    inventory.exceptions(std::ios::badbit | std::ios::failbit);
    inventory << "label\tneeds_seven\n";
    for (const auto& cut : allowed)
        inventory << field(label(cut)) << '\t' << (cut.legs.size() == 2) << '\n';
    inventory.close();
    std::ofstream rows(dir / "residues.tsv");
    rows.exceptions(std::ios::badbit | std::ios::failbit);
    rows << "kind\tlabel\tstatus\tsamples\tdetail\n"
         << "PoleLocations\tDenominators\t" << (bad.empty() ? "PASS" : "FAIL") << "\t0\t"
         << (bad.empty() ? "All denominators are physical" : field(a.format(bad.front()))) << std::endl;
    bool ok = bad.empty();
    std::size_t checked = 0, skipped = 0, vanishing = 0;
    if (!poles_only) {
        amplitude test(graph.particles, sewing, lower);
        const amp_expression candidate(a, graph.root, graph.masses);
        auto report = validation_detail::residue_screen::run(test, candidate, options);
        check_zeros(report.checks, allowed, sewing, lower, a, graph, candidate, options);
        bool reference_free = false;
        for (const auto& r : report.checks) {
            rows << r.kind << '\t' << field(r.label) << '\t' << notebook_output::status(r.status)
                 << '\t' << r.samples << '\t' << field(r.detail) << '\n';
            ok &= r.status == check_outcome::pass;
            if (r.kind == "Reference") reference_free = true;
            // A topology can have an identically zero lower amplitude for
            // these helicities. A remaining denominator must then have zero
            // residue. Require the same unique allowed pole in either case.
            if ((r.kind == "Physical" || r.kind == "Spurious") && r.samples) {
                if (r.kind == "Physical") ++checked;
                else ++vanishing;
                ok &= available.erase(r.label) == 1;
            }
        }
        for (const auto& note : report.skipped_residues) {
            const auto sep = note.find(" needs ");
            if (sep == std::string::npos) throw std::runtime_error("Missing lower amplitude label");
            const auto pole = note.substr(0, sep);
            rows << "Physical\t" << pole << "\tSKIPPED\t0\t" << field(note.substr(sep + 1)) << '\n';
            ++skipped;
            // A missing four-, five- or six-point target requires investigation.
            ok &= unavailable.erase(pole) == 1;
        }
        ok &= reference_free && unavailable.empty() && available.empty() &&
              checked + vanishing + skipped == allowed.size();
    }
    rows.close();
    const auto status = !ok ? "REVIEW" : poles_only ? "LOCATIONS_PASS" : "AVAILABLE_PASS";
    std::ofstream audit(dir / "audit.tsv");
    audit.exceptions(std::ios::badbit | std::ios::failbit);
    audit << "state\tseed\tsamples_per_cut\tmode\tallowed_poles\tnonphysical\tchecked\tvanishing\tskipped\tstatus\n"
          << state << '\t' << *options.seed << '\t' << (poles_only ? 0 : options.samples_per_cut)
          << '\t' << (poles_only ? "locations" : "residues") << '\t' << allowed.size()
          << '\t' << bad.size() << '\t' << checked << '\t' << vanishing
          << '\t' << skipped << '\t' << status << '\n';
    audit.close();
    std::cout << "State " << state << ' ' << status << ", " << bad.size() << " nonphysical factors, "
              << checked << " product checks, " << vanishing << " zero-residue checks, "
              << skipped << " skipped" << std::endl;
    return ok;
}
} // namespace

int main(int argc, char** argv) try {
    if (argc < 6) throw std::invalid_argument("Expected MODELS FROZEN_DATA NEW_OUTPUT SEED WORKERS [STATE]");
    const fs::path input = fs::path(argv[2]) / "expressions", output = argv[3];
    validation_options options;
    options.seed = number(argv[4]);
    options.workers = number(argv[5]);
    bool poles_only = false;
    std::optional<unsigned> selected;
    for (int i = 6; i < argc; ++i) {
        const std::string_view arg(argv[i]);
        if (arg == "--poles-only") poles_only = true;
        else if (arg == "--samples-per-cut" && i + 1 < argc) options.samples_per_cut = number(argv[++i]);
        else if (!selected) selected = number(arg);
        else throw std::invalid_argument("Unexpected option");
    }
    if (!options.workers || options.samples_per_cut < 4)
        throw std::invalid_argument("Use positive workers and at least four samples per cut");
    std::set<unsigned> states;
    if (selected) states.insert(*selected);
    else for (const auto& entry : fs::directory_iterator(input))
        if (entry.path().extension() == ".expr") states.insert(number(entry.path().stem().string()));
    if (states.empty() || !fs::create_directories(output))
        throw std::invalid_argument("Use a nonempty input and a fresh output directory");

    const auto sewing = make_sewing_model(model(argv[1], 1, "SM"));
    const model lower = poles_only ? sewing.elementary : model(argv[1], 2, "SM", 6);
    if (!poles_only && std::none_of(lower.vertices().begin(), lower.vertices().end(),
                                   [](const auto& row) { return row.legs.size() == 6; }))
        throw std::invalid_argument("Missing six-point model parts");
    std::vector<std::string> family;
    bool ok = true;
    for (auto state : states) {
        const auto file = input / (std::to_string(state) + ".expr");
        Algebra a;
        std::ifstream stream(file);
        const auto graph = sm_catalog::read_expression(stream, a);
        if (graph.particles.size() != 8) throw std::invalid_argument("Wrong archive multiplicity");
        auto names = graph.particles;
        unsigned count = 1, mask = 0;
        for (auto& name : names) {
            const auto& p = lower.particle(name);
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
        ok &= check(output / std::to_string(state), state, sewing, lower, a, graph, options, poles_only);
    }
    return ok ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 2;
}
