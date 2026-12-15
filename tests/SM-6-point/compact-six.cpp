// compact-six MODELS SHORTLIST.tsv OUTPUT_DIR > comparison.tsv
// Only compare shortlisted six-point candidates with the same external order.
// The plain file contains amp_expression::str(), not its display formatting.
// Feed SELECTED graphs to the standard physical-model writer and verifier.
// This tool never edits the model, discovers files or expands graphs to text.
#include "expression-archive.hpp"
#include "amp_expression.hpp"
#include "model.hpp"

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace hepcat;
namespace fs = std::filesystem;
using strings = std::vector<std::string>;

void require(bool ok, const std::string& reason) {
    if (!ok) throw std::runtime_error(reason);
}

strings split(const std::string& text, char delimiter) {
    std::istringstream row(text);
    strings fields;
    for (std::string field; std::getline(row, field, delimiter);)
        fields.push_back(field);
    if (!text.empty() && text.back() == delimiter) fields.emplace_back();
    return fields;
}

struct comparison {
    std::string name, status, graph, detail;
    amplitude_form_size old_size{}, new_size{};
    std::uint64_t seed = 0;
    std::size_t compared = 0;

    void print() {
        for (char& c : detail) if (c == '\t' || c == '\n' || c == '\r') c = ' ';
        std::cout << name << '\t' << status << '\t'
                  << old_size.complexity << '\t' << new_size.complexity << '\t'
                  << old_size.leaves << '\t' << new_size.leaves << '\t'
                  << seed << '\t' << compared << '\t' << graph << '\t' << detail << std::endl;
    }
};

// Keep derived masses and couplings consistent across both expressions.
// high_energy_parameter_points produces rational model inputs. The identity
// check itself uses ordinary on-shell momenta, with coherent color projections.
void compare_signed(const model& sm, const Algebra& a, const amp_expression& frozen,
                    const amp_expression& candidate, identity_check_options options,
                    comparison& row) {
    strings active;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const Id id = static_cast<Id>(i);
        if (a.node(id).head == "ModelParameter") active.push_back(a.format(id));
    }
    auto points = sm.high_energy_parameter_points(active);
    if (active.empty()) points.emplace_back();
    require(!points.empty(), "unknown SM parameter scope");
    // Stable across orderings and splits of the shortlist.
    std::uint32_t hash = 2166136261u;
    for (unsigned char c : row.name) hash = (hash ^ c) * 16777619u;
    row.seed = std::uint64_t(hash) << 16;
    constexpr std::size_t samples = 64;
    Algebra numeric;
    for (std::size_t i = 0; i < points.size(); ++i) {
        require(points[i].size() == active.size(), "unexpected parameter scope");
        options.parameters.clear();
        for (const auto& [key, binding] : points[i]) {
            mpq_class value;
            require(numeric.number(numeric.parse(binding), value), "non-rational binding for " + key);
            options.parameters.emplace(key, value.get_str());
        }
        options.seed = row.seed + 4096 * i;
        options.samples = samples / points.size() + (i < samples % points.size());
        const auto report = frozen.check_identity(candidate, options);
        row.compared += report.compared;
        if (!report.passed() || report.compared != options.samples) {
            row.status = report.status == identity_check_status::mismatch ? "MISMATCH" : "UNRESOLVED";
            row.detail = "parameter set " + std::to_string(i + 1) + ", sample " +
                         std::to_string(report.failing_sample.value_or(report.seed)) + " " + report.detail;
            return;
        }
    }
    require(row.compared == samples, "incomplete signed comparison");
}

void compare(const model& sm, const strings& fields, const fs::path& output, comparison& row) {
    const auto legs = split(fields[1], ',');
    require(legs.size() == 6, "expected six ordered particles");
    Algebra a;
    std::ifstream in(fields[2]);
    require(in.is_open(), "cannot open frozen graph");
    const auto graph = sm_catalog::read_expression(in, a);
    require(graph.particles == legs, "different external order");
    identity_check_options options;
    for (std::size_t i = 0; i < legs.size(); ++i) {
        const auto& leg = sm.particle(legs[i]);
        require(leg.mass == graph.masses[i], "incorrect mass for " + legs[i]);
        a.parse(leg.mass);
        options.color_representations.push_back(leg.color == 3 && leg.antiname == legs[i] ? -3 : leg.color);
    }
    std::ifstream plain(fields[3]);
    std::string text;
    require(bool(std::getline(plain, text)) && !text.empty(), "missing candidate expression");
    plain >> std::ws;
    require(plain.eof() && !plain.bad(), "expected one expression per candidate file");
    const Id root = a.parse(text);
    const amp_expression frozen(a, graph.root, graph.masses);
    const amp_expression candidate(a, root, graph.masses);
    row.old_size = {frozen.complexity(), frozen.leaf_count(), true};
    row.new_size = {candidate.complexity(), candidate.leaf_count(), true};
    if (!row.new_size.preferred_to(row.old_size)) {
        row.status = "KEEP";
        row.detail = "no reduction";
        return;
    }
    require(root != a.integer(0) && graph.root != a.integer(0), "refusing to change the zero inventory");
    const auto poles = sm.nonphysical_denominators(legs, candidate);
    if (!poles.empty()) {
        row.status = "NONPHYSICAL";
        row.detail = poles.front();
        return;
    }
    compare_signed(sm, a, frozen, candidate, options, row);
    if (!row.status.empty()) return;

    const auto target = output / (row.name + ".expr");
    const auto temporary = output / (row.name + ".expr.tmp");
    require(!fs::exists(target) && !fs::exists(temporary), "output graph already exists");
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(temporary);
    sm_catalog::write_expression(out, a, {legs, graph.masses, root});
    out.close();
    fs::rename(temporary, target);
    row.graph = target.string();
    row.status = "SELECTED";
    row.detail = "physical poles and signed agreement";
}
} // namespace

int main(int argc, char** argv) try {
    require(argc == 4, "expected MODELS SHORTLIST.tsv OUTPUT_DIR");
    std::ifstream input(argv[2]);
    std::string line;
    require(bool(std::getline(input, line)), "missing shortlist");
    if (!line.empty() && line.back() == '\r') line.pop_back();
    require(line == "case\tlegs\tgraph\tpath_to_plain",
            "expected case, legs, graph, path_to_plain header separated by tabs");
    const model sm(argv[1], 2, "SM", 5);
    fs::create_directories(argv[3]);
    std::set<std::string> names;
    std::cout << "case\tstatus\told_complexity\tnew_complexity\told_leaves\tnew_leaves"
                 "\tseed\tcompared\tgraph\tdetail" << std::endl;
    bool errors = false;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const auto fields = split(line, '\t');
        require(fields.size() == 4 && !fields[0].empty(), "bad shortlist row");
        comparison row;
        row.name = fields[0];
        require(row.name.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_+-.")
                    == std::string::npos && names.insert(row.name).second, "unsafe or repeated case name");
        try {
            compare(sm, fields, argv[3], row);
        } catch (const std::exception& e) {
            row.status = "ERROR";
            row.detail = e.what();
            errors = true;
        }
        row.print();
    }
    require(!input.bad() && !names.empty() && bool(std::cout), "empty shortlist or stream error");
    return errors ? 1 : 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 2;
}
