// Compare two ways of contracting the same six-point SM trees. From the
// checkout root, with the native library built in $BUILD, run
/*
   c++ -O2 -std=c++17 -Icsource tests/benchmarks/benchmark-sewing-reuse.cpp \
     "$BUILD/libhepcat_reduce.a" -lgmpxx -lgmp -pthread -o "$BUILD/benchmark-sewing-reuse"
   python3 tests/SM-6-point/sewing_seeds.py --models models --output "$BUILD/seeds"
   python3 tests/SM-6-point/inventory.py --output "$BUILD/manifest.tsv"
   HEPCAT_SPINAS_DIR=/path/to/spinas "$BUILD/benchmark-sewing-reuse" . "$BUILD/seeds" \
     "$BUILD/paired" "$BUILD/manifest.tsv" sm6f_014bf2cdce14 8
   "$BUILD/benchmark-sewing-reuse" . "$BUILD/seeds" "$BUILD/checks" "$BUILD/manifest.tsv" --scan 4
*/
// Use sm-spin-sum.cpp on paired/{explicit,reuse} with the same points.
// Supply the full inventory in original order or cases.tsv with explicit
// per-case seeds. The default is eight signed probes per helicity.
// The signed check here compares two representations, independently of
// squared spin sums. Neither construction reads a reference amplitude.

#include "sewing_blocks.hpp"
#include "sm-spin-export.hpp"
#include "validation_color.hpp"
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

namespace fs = std::filesystem;
using namespace hepcat;
using namespace hepcat::generation;

namespace {
using timer = std::chrono::steady_clock;
double seconds(timer::time_point start) {
    return std::chrono::duration<double>(timer::now() - start).count();
}

std::uint64_t number(const std::string& text) {
    std::uint64_t n;
    const auto end = text.data() + text.size();
    const auto result = std::from_chars(text.data(), end, n);
    if (result.ec != std::errc{} || result.ptr != end)
        throw std::invalid_argument("Expected an unsigned integer, got " + text);
    return n;
}

std::vector<std::string> split(const std::string& line, char delimiter) {
    std::istringstream stream(line);
    std::vector<std::string> fields;
    for (std::string field; std::getline(stream, field, delimiter);)
        fields.push_back(field);
    return fields;
}

struct entry {
    std::string family, helicity, labels;
    std::uint64_t seed;
};

std::vector<entry> read_cases(const fs::path& path, const std::string& selection, std::uint64_t first,
                              std::uint64_t stride) {
    std::ifstream input(path);
    if (!input)
        throw std::runtime_error("Cannot open " + path.string());
    std::map<std::string, std::size_t> column;
    std::set<std::pair<std::string, std::string>> seen;
    std::vector<entry> rows;
    std::uint64_t index = 0;
    for (std::string line; std::getline(input, line);) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        const auto fields = split(line, '\t');
        if (column.empty()) {
            for (std::size_t i = 0; i < fields.size(); ++i)
                column.emplace(fields[i], i);
            continue;
        }
        // direct-campaign.py seeds each case by its original inventory index,
        // before jobs are interleaved across sectors. Keep any supplied seed.
        const auto original = index++;
        const auto& family = fields.at(column.at("family"));
        if (selection != "--scan" && selection != family)
            continue;
        const auto& h = fields.at(column.at("helicity"));
        if (!seen.emplace(family, h).second)
            throw std::runtime_error("Duplicate helicity " + h);
        if (original % stride != first)
            continue;
        const auto seed =
            column.count("seed")
                ? number(fields.at(column.at("seed")))
                : 961813 + (column.count("index") ? number(fields.at(column.at("index"))) : original);
        rows.push_back({family, h, fields.at(column.at("legs")), seed});
    }
    if (input.bad() || rows.empty())
        throw std::runtime_error("Cannot read cases for " + selection);
    return rows;
}

void check_model(const model& m, std::size_t legs, std::size_t count) {
    if (m.is_feynman() || m.vertices().size() != count ||
        std::any_of(m.vertices().begin(), m.vertices().end(), [legs](const auto& vertex) {
            return vertex.legs.size() != legs || vertex.pending_constructive_derivation;
        }))
        throw std::runtime_error("Use the two restricted models from sewing_seeds.py");
}
std::string score(const amp_expression& amplitude) {
    try {
        return std::to_string(amplitude.complexity());
    } catch (const std::length_error&) {
        // The expansion budget can be too small even for a valid expression.
        return "unavailable";
    }
}
} // namespace

int main(int argc, char** argv) try {
    const bool scan = argc >= 6 && std::string(argv[5]) == "--scan";
    if (argc != 6 && argc != 7 && !(scan && argc == 9))
        throw std::invalid_argument("Usage: benchmark-sewing-reuse CHECKOUT SEEDS NEW_DIR MANIFEST_TSV "
                                    "(FAMILY | --scan) [SIGNED_POINTS [SHARD SHARDS]]");
    const auto root = fs::canonical(argv[1]), seeds = fs::canonical(argv[2]);
    const auto output = fs::absolute(argv[3]);
    const std::string family = argv[5];
    const auto samples = argc >= 7 ? number(argv[6]) : 8;
    if (!samples)
        throw std::invalid_argument("At least one signed sample is required");
    const auto first = argc == 9 ? number(argv[7]) : 0, stride = argc == 9 ? number(argv[8]) : 1;
    if (first >= stride)
        throw std::invalid_argument("Expected a zero-based shard number below SHARDS");
    const auto rows = read_cases(argv[4], family, first, stride);
    const model cubic(seeds, 1, "SM"), four(seeds, 2, "SM");
    check_model(cubic, 3, 71);
    check_model(four, 4, 9);
    if (!scan && rows.size() != spin_bench::helicity_count(cubic, split(rows.front().labels, ',')))
        throw std::runtime_error("Incomplete helicity inventory for " + family);
    if (!fs::create_directories(output))
        throw std::runtime_error("Output already exists: " + output.string());
    fs::copy_file(seeds / "sewing-inputs.json", output / "sewing-inputs.json");

    const auto start = timer::now();
    const auto blocks = match_vector_blocks(cubic, four);
    if (!blocks || blocks->corrections != 9)
        throw std::runtime_error("Could not match the nine four-point inputs");
    std::cout << family << "  Matched nine four-point inputs in " << seconds(start) << " s\n";

    std::ofstream summary(output / "summary.tsv");
    summary.exceptions(std::ios::badbit | std::ios::failbit);
    summary << std::setprecision(12)
            << "family\thelicity\tlegs\tseed\texplicit_seconds\treuse_seconds"
               "\texplicit_trees\treuse_trees\tinputs\tdistinct_contractions\treused_contractions\tgrouped_"
               "summands"
               "\texplicit_complexity\treuse_complexity\texplicit_leaves\treuse_leaves"
               "\trequested\tcompared\tstatus\tfailing_sample\tdetail\n";
    std::vector<spinas_component> reference, grouped;
    for (const auto& row : rows) {
        const auto legs = split(row.labels, ',');
        std::cout << row.labels << "  seed " << row.seed << std::endl;
        identity_check_options options;
        options.samples = samples;
        options.seed = row.seed;
        for (const auto& leg : legs) {
            const auto& p = cubic.particle(leg);
            options.color_representations.push_back(p.color == 3 && leg == p.antiname ? -3 : p.color);
        }

        // Time only the two construction calls. Matching is shared and the
        // signed probes, complexity calculations and exports are separate.
        std::size_t count = 0, grouped_count = 0;
        sewing_reuse_report reuse;
        const auto t1 = timer::now();
        auto a = sew_matched_trees_explicit(*blocks, legs, count);
        const double explicit_time = seconds(t1);
        const auto t2 = timer::now();
        auto b = sew_matched_trees(*blocks, legs, grouped_count, &reuse);
        const double reuse_time = seconds(t2);
        // Compare in one arena. Identical expressions require no numerical
        // probes. In family mode always run the requested signed comparison.
        bool identical = false;
        if (scan) {
            Algebra graph;
            auto lhs = validation_detail::import_expression(graph, a);
            auto rhs = validation_detail::import_expression(graph, b);
            identical = lhs == rhs;
        }
        const auto check = identical ? identity_check_report{} : a.check_identity(b, options);
        const bool ok =
            (identical || (check.passed() && check.compared == samples)) && count == grouped_count;
        const char* status = count != grouped_count                            ? "TREE_COUNT_MISMATCH"
                             : identical                                       ? "IDENTICAL"
                             : ok                                              ? "PASS"
                             : check.status == identity_check_status::mismatch ? "MISMATCH"
                                                                               : "UNRESOLVED";
        summary << row.family << '\t' << row.helicity << '\t' << row.labels << '\t' << row.seed << '\t'
                << explicit_time << '\t' << reuse_time << '\t' << count << '\t' << grouped_count << '\t'
                << reuse.inputs << '\t' << reuse.distinct_contractions << '\t' << reuse.reused_contractions
                << '\t' << reuse.grouped_summands << '\t' << (scan ? "" : score(a)) << '\t'
                << (scan ? "" : score(b)) << '\t' << a.leaf_count() << '\t' << b.leaf_count() << '\t'
                << samples << '\t' << check.compared << '\t' << status << '\t';
        if (check.failing_sample)
            summary << *check.failing_sample;
        summary << '\t' << check.detail << std::endl;
        if (count != grouped_count)
            throw std::runtime_error("Different tree counts for " + row.labels);
        if (!ok)
            throw std::runtime_error("Signed comparison failed for " + row.labels + ". " + check.detail);
        std::cout << "  " << count << " trees, " << status << ", " << check.compared
                  << " signed samples. Explicit " << explicit_time << " s, reuse " << reuse_time << " s\n";
        if (scan)
            continue;
        reference.push_back({legs, std::move(a)});
        grouped.push_back({legs, std::move(b)});
    }
    summary.close();
    if (scan)
        return 0;
    const auto states = spin_bench::write_family(root, output / "explicit", cubic, reference);
    if (spin_bench::write_family(root, output / "reuse", cubic, grouped) != states)
        throw std::runtime_error("Exported spin counts disagree");
    std::cout << rows.size() << " helicity components, " << states << " spin states per project in " << output
              << '\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
