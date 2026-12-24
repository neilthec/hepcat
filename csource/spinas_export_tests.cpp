// Optional output path retains the representative eeAA project for external integrations.
#include "spinas_export.hpp"
#include "sewing_model.hpp"
#include "spinas_open_current.hpp"
#include "spinas_spin_cost.hpp"
#include "spinas_spin_tensor.hpp"
#include "reduce.hpp"
#include "validation_color.hpp"
#include <chrono>
#include <fstream>
#include <regex>
#include <iostream>
#include <stdexcept>

using namespace hepcat;
namespace fs = std::filesystem;
namespace {
void check_automatic_export(const fs::path& directory, const model& sm, spinas_export_options options) {
    // The source cost of independent color coefficients can change the
    // decision even at fixed graph size. Long runs amortize compilation.
    using spinas_detail::prefer_graph;
    if (prefer_graph(7000, 1, false, 1) || !prefer_graph(7000, 6, false, 100000) ||
        prefer_graph(7000, 6, false, 1000000) || !prefer_graph(421166, 24, true, 1000000))
        throw std::runtime_error("Graph planning lost size, color or amortization dependence");

    // A physical six-vector family below the old leaf threshold. Verify
    // that discarding a trial leaves exactly the native metadata and code.
    const auto input = make_sewing_model(sm);
    const std::vector<std::string> legs{"W+", "W-", "Z", "Z", "W+", "W-"};
    std::size_t trees = 0;
    const std::vector<spinas_component> family{
        {legs, generation::sew_matched_trees(input.blocks, legs, trees)}};
    if (!trees || family.front().expression.leaf_count() >= options.graph_leaf_threshold)
        throw std::runtime_error("Unexpected six-vector planning fixture");
    options.name = "vector_example";
    const auto chosen = write_spinas_process(directory / "automatic", sm, family, options);
    options.expected_spin_sums = 1000000;
    const auto repeated = write_spinas_process(directory / "repeated", sm, family, options);
    options.numerical_method = NumericalMethod::Compiled;
    const auto compiled = write_spinas_process(directory / "compiled", sm, family, options);
    std::ifstream a(repeated.directory / "process.cpp"), b(compiled.directory / "process.cpp");
    using iter = std::istreambuf_iterator<char>;
    if (chosen.numerical_method != NumericalMethod::Graph ||
        repeated.numerical_method != NumericalMethod::Compiled ||
        !fs::is_regular_file(chosen.directory / "process.hcg") ||
        fs::exists(repeated.directory / "process.hcg") ||
        repeated.parameter_names != compiled.parameter_names ||
        repeated.spin_plans.size() != repeated.helicities.size() ||
        chosen.helicities != repeated.helicities || chosen.normalization != repeated.normalization ||
        !a || !b || !std::equal(iter(a), iter(), iter(b), iter()))
        throw std::runtime_error("Automatic export lost the selected process or contaminated its fallback");
}

void check_color_tensors() {
    using namespace validation_detail;
    Algebra a;
    const std::vector<int> reps{3, -3, 8, 8};
    auto network = [&](std::initializer_list<const char*> factors) {
        std::vector<Id> ids;
        for (auto text : factors)
            ids.push_back(a.parse(text));
        return color_network(a, reps, ids);
    };
    auto ab = network(
        {"ColorGenerator[ColorIndex[1],k,ColorIndex[3]]", "ColorGenerator[k,ColorIndex[2],ColorIndex[4]]"});
    auto ba = network(
        {"ColorGenerator[ColorIndex[1],k,ColorIndex[4]]", "ColorGenerator[k,ColorIndex[2],ColorIndex[3]]"});
    auto comm = network(
        {"ColorStructure[ColorIndex[3],ColorIndex[4],c]", "ColorGenerator[ColorIndex[1],ColorIndex[2],c]"});
    mpq_class norm = 0, interference = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int x = 0; x < 8; ++x)
                for (int y = 0; y < 8; ++y) {
                    std::vector<int> colors{i, j, x, y};
                    auto first = ab(colors), second = ba(colors);
                    if (first - second != color_number(0, 1) * comm(colors))
                        throw std::runtime_error("Incorrect SU(3) commutator");
                    mpq_class metric(1, color_basis::metric(x) * color_basis::metric(y));
                    norm += metric * (first.real() * first.real() + first.imag() * first.imag());
                    interference += metric * (std::conj(first) * second).real();
                }
    // Tr(sum_ab T_b T_a T_a T_b) and Tr(sum_ab T_b T_a T_b T_a).
    if (norm != mpq_class(16, 3) || interference != -mpq_class(2, 3))
        throw std::runtime_error("Incorrect external SU(3) normalization or interference");
}
// Two quark color flows interfere for equal colors. The generator must emit
// their two kinematic coefficients just once, even though there are four
// distinct color profiles (neither flow, either one, and both).
void check_color_export(const fs::path& directory, const model& sm, spinas_export_options options) {
    options.name = "color_flows";
    const std::vector<std::string> legs{"u", "U", "c", "C"};
    std::vector<std::string> masses;
    for (const auto& leg : legs) masses.push_back(sm.particle(leg).mass);
    const std::string direct = "Times[ColorDelta[ColorIndex[1],ColorIndex[2]],ColorDelta[ColorIndex[3],ColorIndex[4]]]";
    const std::string crossed = "Times[ColorDelta[ColorIndex[1],ColorIndex[4]],ColorDelta[ColorIndex[3],ColorIndex[2]]]";
    auto pair = [](int left, int right, const std::string& chirality) {
        auto spin = [&](int i) { return "Spinor[\"Spin\",\"" + chirality + "\"," + std::to_string(i) + "]"; };
        return "SpinorChain[" + spin(left) + "," + spin(right) + "]";
    };
    const auto expression = "Times[" + pair(1, 2, "Angle") + "," + pair(3, 4, "Square") +
        ",Plus[" + direct + ",Times[2," + crossed + "]]]";
    write_spinas_process(directory, sm, {{legs, amp_expression(expression, masses)}}, options);
    std::ifstream generated(directory / "process.cpp");
    const std::string code{std::istreambuf_iterator<char>(generated), {}};
    if (code.find("const auto basis1 =") == std::string::npos ||
        code.find("const auto basis2 =") != std::string::npos ||
        code.find("std::norm(basis0 + basis1)") == std::string::npos)
        throw std::runtime_error("Expected two kinematic coefficients and their coherent color sum");
}
void check_tensor_accumulation() {
    spinas_detail::spin_tensor_plan plan;
    const auto s = plan.leaf({0, 0}, {"2"});
    const auto x = plan.leaf({2, 0}, {"1", "2", "3"});
    const auto y = plan.leaf({0, 2}, {"4", "5", "6"});
    const auto z = plan.leaf({1, 1}, {"7", "8", "9", "10"});
    const auto v = plan.leaf({2, 2}, std::vector<std::string>(9, "1"));
    const auto square = plan.combine({z, z}, false);
    const auto outer = plan.combine({x, y}, false);
    const auto scaled = plan.combine({s, v}, false);
    const auto sum = plan.combine({v, outer, square, scaled, v, v}, true);
    const auto code = plan.emit({sum}, {2, 2}, "std::norm(basis0)");
    const auto start = code.find("ops[] = {");
    if (start == std::string::npos) throw std::runtime_error("Missing tensor instructions");
    auto words = code.substr(start + 9, code.find('}', start) - start - 9);
    std::replace(words.begin(), words.end(), ',', ' ');
    std::istringstream stream(words);
    std::vector<unsigned> kinds, targets, counts;
    for (unsigned op, dst, n; stream >> op >> dst >> n;) {
        kinds.push_back(op);
        targets.push_back(dst);
        unsigned args = (op & 3) == 1 ? 2 : 6;
        if (!(op & 3)) {
            stream >> args;
            counts.push_back(args);
        }
        for (unsigned i = 0, operand; i < args; ++i)
            if (!(stream >> operand)) throw std::runtime_error("Truncated tensor instruction");
    }
    // Only the overlapping square requires its own convolution. Start the
    // result with v, add x*y, the square, s*v and finally both copies of v.
    if (kinds != std::vector<unsigned>{2, 0, 6, 4, 5, 4} || counts != std::vector<unsigned>{1, 1, 2} ||
        targets[0] == targets[1] ||
        !std::all_of(targets.begin() + 1, targets.end(), [&](auto t) { return t == targets[1]; }))
        throw std::runtime_error("Expected fused tensor products in the original sum order");
}

// A long sum needs almost no scatter table. It can fit the same total
// number of words even if it exceeds the old instruction-only cut.
void check_tensor_budget() {
    auto accepted = [](unsigned terms) {
        spinas_detail::spin_tensor_plan plan;
        const auto leaf = plan.leaf({1}, {"1", "2"});
        const auto root = plan.combine(std::vector<unsigned>(terms, leaf), true);
        return !plan.emit({root}, {1}, "std::norm(basis0)").empty();
    };
    if (!accepted(530000) || accepted(800000))
        throw std::runtime_error("Spin tensor tables did not share a bounded budget");
}

// Exercise all four endpoint shapes, both crossing signs and shared matrix
// prefixes. Each of 4^4 words begins at the same two massive spin columns.
void check_chain_stream(const fs::path& directory, const model& sm, spinas_export_options options) {
    const std::vector<std::string> legs{"A.-", "A.+", "W+", "W-"};
    const std::vector<std::string> masses{"0", "0", sm.particle("W+").mass, sm.particle("W-").mass};
    const std::string x = R"(Spinor["Spin","Angle",3])", y = R"(Spinor["Spin","Lower","Square",4])";
    const std::string a = R"(Spinor["Helicity","Angle",1])", b = R"(Spinor["Helicity","Square",2])";
    std::string expr = "Times[SpinorChain[" + b + "," + y + "],SpinorChain[" + x + ",Mom[1]," +
                       y + "],SpinorChain[" + a + ",Mom[3]," + b + "],Plus[";
    for (int i = 0; i < 256; ++i) {
        if (i) expr += ",";
        expr += "SpinorChain[" + x;
        for (int k = 0; k < 4; ++k)
            expr += ",Mom[" + std::to_string(1 + ((i >> (2*k)) & 3)) + "]";
        expr += "," + a + "]";
    }
    const std::vector<spinas_component> family{{legs, amp_expression(expr + "]]", masses)}};
    options.name = "chain_stream";
    options.fixed_helicities = {{0,-2},{1,2}};
    auto emit = [&](const fs::path& path) {
        write_spinas_process(path, sm, family, options);
        std::ifstream file(path / "process.cpp");
        return std::string(std::istreambuf_iterator<char>(file), {});
    };
    const auto code = emit(directory);
    const auto steps = code.find("steps[] = {"), dots = code.find("dots[] = {");
    if (steps == std::string::npos || dots == std::string::npos ||
        code.find("rsquare(-1, false)") == std::string::npos || code.find("langle(1, true)") == std::string::npos)
        throw std::runtime_error("Missing chain program or wrong massive spinor orientation");
    // The short mixed chain reuses the first prefix. The massless chain adds one.
    auto rows = [&](size_t start) {
        return code.substr(start, code.find("};", start)-start);
    };
    const auto prefixes = rows(steps);
    if (std::count(prefixes.begin(), prefixes.end(), '{') != 1 + 2*(4 + 16 + 64 + 256) + 1)
        throw std::runtime_error("Failed to share spinor-chain prefixes");
    std::map<unsigned,unsigned> masks;
    std::istringstream lines(rows(dots));
    std::string line;
    while (std::getline(lines,line)) {
        unsigned dst, left, right, negative;
        char sep;
        if (std::istringstream(line) >> sep >> dst >> sep >> left >> sep >> right >> sep >> negative)
            masks[dst/4] |= (1u << (dst%4)) | (negative << 4);
    }
    std::map<unsigned,unsigned> counts;
    for (auto [chain, mask] : masks) ++counts[mask];
    // Spin slots 2*left+right, with the crossing sign stored in bit four.
    if (counts != std::map<unsigned,unsigned>{{1,1}, {3,1}, {16+5,256}, {16+15,1}})
        throw std::runtime_error("Lost a spin column or crossing sign in the chain table");
    options.max_spin_coefficients = 32;
    if (emit(directory / "bounded").find("dots[] = {") != std::string::npos)
        throw std::runtime_error("Chain table exceeded the spin workspace budget");
}

// A synthetic e,E,W+,W- polynomial. The square of the repeated sum must use
// both spin slots of each vector, as must the endpoints of <3|p1|3] and <4|p2|4].
void check_tensor_spin_sum(const fs::path& directory, const model& sm, spinas_export_options options) {
    options.name = "mixed_spins";
    const std::vector<std::string> legs{"e", "E", "W+", "W-"};
    std::vector<std::string> masses;
    for (const auto& leg : legs) masses.push_back(sm.particle(leg).mass);
    auto brackets = [](int i, int j) {
        const auto left = std::to_string(i), right = std::to_string(j);
        return "Plus[SpinorChain[Spinor[\"Spin\",\"Angle\"," + left + "],Spinor[\"Spin\",\"Angle\"," + right +
               "]],SpinorChain[Spinor[\"Spin\",\"Square\"," + left + "],Spinor[\"Spin\",\"Square\"," + right + "]]]";
    };
    const auto vectors = brackets(3, 4);
    const auto polynomial =
        "Plus[Times[" + brackets(1, 2) + ",Plus[Times[MomProd[1,2],Power[" + vectors + ",2]],"
        "Times[SpinorChain[Spinor[\"Spin\",\"Angle\",3],Mom[1],Spinor[\"Spin\",\"Square\",3]],"
        "SpinorChain[Spinor[\"Spin\",\"Angle\",4],Mom[2],Spinor[\"Spin\",\"Square\",4]]]]],"
        "Times[MomProd[1,2]," + brackets(1, 3) + "," + brackets(2, 4) + "," + vectors + "]]";
    const std::vector<spinas_component> family{{legs, amp_expression(polynomial, masses)}};
    for (auto style : {spinas_code_style::optimized, spinas_code_style::readable}) {
        options.code_style = style;
        const bool optimized = style == spinas_code_style::optimized;
        const auto path = directory / (optimized ? "optimized" : "readable");
        const auto project = write_spinas_process(path, sm, family, options);
        std::ifstream generated(path / "process.cpp");
        const std::string code{std::istreambuf_iterator<char>(generated), {}};
        const auto sum = code.find("::spin_sum() const");
        if (project.spin2 != std::vector<int>{1, 1, 2, 2} || project.normalization != 0.25 ||
            sum == std::string::npos || (code.find("tensor_spin_sum_", sum) != std::string::npos) != optimized ||
            (!optimized && (code.find("fixed_helicity_spin_sum") != std::string::npos ||
                            code.find("tensor_spin_sum_") != std::string::npos ||
                            code.find("amp_squared(spins)", sum) == std::string::npos)))
            throw std::runtime_error("Incorrect mixed vector and fermion spin sum export");
    }
    // The same amplitude should amortize the extra generated code only
    // when enough spin sums are requested. Keep every polarized entry.
    auto plan_for = [&](const char* name, std::uint64_t calls, std::size_t budget) {
        auto opt = options;
        opt.code_style = spinas_code_style::optimized;
        opt.expected_spin_sums = calls;
        opt.max_spin_coefficients = budget;
        const auto project = write_spinas_process(directory / name, sm, family, opt);
        if (project.spin_plans.size() != 1 || project.helicities.size() != 1 ||
            project.spin_plans.front().workspace_coefficients > budget || project.normalization != 0.25)
            throw std::runtime_error("Invalid spin cost accounting");
        std::ifstream generated(directory / name / "process.cpp");
        const std::string text{std::istreambuf_iterator<char>(generated), {}};
        const auto& selected = project.spin_plans.front();
        if ((text.find("tensor_spin_sum_") != std::string::npos) != (selected.method == "tensor") ||
            text.find("::amp(const Spins&") == std::string::npos)
            throw std::runtime_error("Reported plan and emitted code disagree");
        return selected;
    };
    const auto hot = plan_for("hot", 1000000, 262144);
    if (hot.method != "tensor" || !hot.workspace_coefficients || hot.generation_ns <= 0 ||
        hot.compilation_ns <= 0 || hot.evaluation_ns >= hot.scalar_ns)
        throw std::runtime_error("Missing tensor advantage for repeated sums");
    const auto crossing = static_cast<std::uint64_t>(
        (hot.generation_ns + hot.compilation_ns) / (hot.scalar_ns - hot.evaluation_ns));
    if (plan_for("below", crossing, 262144).method != "scalar" ||
        plan_for("above", crossing + 1, 262144).method != "tensor" ||
        plan_for("no_spin_memory", 1000000, 0).method != "scalar" ||
        plan_for("polarized_only", 0, 262144).method != "scalar")
        throw std::runtime_error("Spin planner ignored the break-even point or memory cap");

    // Eight massive vectors have 16 spinor slots, but only 3^8 physical
    // projections. This schedule fits the same bounded tensor workspace.
    {
        options.code_style = spinas_code_style::optimized;
        const auto path = directory / "wide";
        const std::vector<std::string> wide{"W+", "W-", "W+", "W-", "W+", "W-", "W+", "W-"};
        std::string product = "Times[";
        for (int i = 1; i < 8; i += 2)
            product += std::string(i > 1 ? "," : "") + "Power[" + brackets(i, i + 1) + ",2]";
        const auto expr = amp_expression(product + "]", std::vector<std::string>(8, sm.particle("W+").mass));
        const auto project = write_spinas_process(path, sm, {{wide, expr}}, options);
        std::ifstream generated(path / "process.cpp");
        const std::string code{std::istreambuf_iterator<char>(generated), {}};
        if (!project.has_fixed_helicity_spin_sum || code.find("tensor_spin_sum_") == std::string::npos ||
            code.find("s<6561;") == std::string::npos)
            throw std::runtime_error("Wide vector spin sum lost a physical projection");
    }
    check_chain_stream(directory / "chain-stream", sm, options);
    // A photon reference denominator activates the Bose conditioning test.
    // All massive projections share the retry at each Bose ordering.
    auto with_photons = legs;
    with_photons.insert(with_photons.end(), {"A.+", "A.+"});
    masses.insert(masses.end(), {"0", "0"});
    const auto guarded = "Times[" + polynomial +
        ",Power[SpinorChain[Spinor[\"Helicity\",\"Angle\",5],Mom[1],"
        "Spinor[\"Helicity\",\"Square\",5]],-1]]";
    options.code_style = spinas_code_style::optimized;
    options.fixed_helicities = {{4, 2}, {5, 2}};
    // Retain the native cancellation retry even above the leaf limit.
    options.graph_leaf_threshold = 1;
    const auto path = directory / "conditioned";
    const auto project = write_spinas_process(path, sm, {{with_photons, amp_expression(guarded, masses)}}, options);
    std::ifstream generated(path / "process.cpp");
    const std::string code{std::istreambuf_iterator<char>(generated), {}};
    if (project.numerical_method != NumericalMethod::Compiled || !project.has_fixed_helicity_spin_sum ||
        code.find("hepcat_spinas::sum_projections") == std::string::npos ||
        code.find("return proc.spin_projections_0()") == std::string::npos ||
        code.find("total += amp_squared(spins);") != std::string::npos)
        throw std::runtime_error("Missing shared projection retry in tensor sum");

    // A trial can change the massless helicity row. Retain the scalar
    // recovery when one possible target lacks a conditioned tensor.
    auto mixed = with_photons, minus = with_photons;
    mixed[5] = minus[4] = minus[5] = "A.-";
    options.fixed_helicities.clear();
    const auto all = directory / "guarded_family";
    std::vector<spinas_component> rows;
    for (const auto& legs : {with_photons, mixed, minus})
        rows.push_back({legs, amp_expression(guarded, masses)});
    const auto full = write_spinas_process(all, sm, rows, options);
    std::ifstream input(all / "process.cpp");
    const std::string source{std::istreambuf_iterator<char>(input), {}};
    if (!full.complete_helicities || full.helicities.size() != 4 ||
        source.find("return proc.spin_projections_3()") == std::string::npos)
        throw std::runtime_error("Missing permuted projection row");
    auto cold = options;
    cold.expected_spin_sums = 1;
    const auto once = write_spinas_process(directory / "single_call", sm, rows, cold);
    if (once.helicities != full.helicities || once.spin_plans.size() != 4 ||
        std::any_of(once.spin_plans.begin(), once.spin_plans.end(),
                    [](const auto& p) { return p.method != "scalar" || p.workspace_coefficients; }))
        throw std::runtime_error("A one-off spin sum paid for a partial Bose retry family");
    rows.back() = {minus, amp_expression(polynomial, masses)};
    const auto partial = directory / "mixed_guards";
    write_spinas_process(partial, sm, rows, options);
    std::ifstream fallback(partial / "process.cpp");
    const std::string text{std::istreambuf_iterator<char>(fallback), {}};
    if (text.find("total += amp_squared(spins);") == std::string::npos ||
        text.find("hepcat_spinas::sum_projections") != std::string::npos)
        throw std::runtime_error("Missing scalar fallback for mixed guard coverage");
}

// A single mixed-helicity source supplies both photon orders. In the
// restricted export the same helicity has a different row number.
void check_fixed_helicity_spin_sum(const fs::path& directory, const model& sm, spinas_export_options options) {
    options.name = "aaWW";
    std::vector<spinas_component> family;
    const std::vector<std::string> rows[] = {
        {"A.+", "A.+", "W-", "W+"}, {"A.+", "A.-", "W-", "W+"}, {"A.-", "A.-", "W-", "W+"}};
    for (const auto& legs : rows)
        family.push_back({legs, sm.retrieve_amplitude(legs)});
    for (bool restricted : {false, true}) {
        if (restricted) options.fixed_helicities = {{0, 2}};
        const auto path = restricted ? directory / "polarized" : directory;
        const auto project = write_spinas_process(path, sm, family, options);
        if (project.complete_helicities == restricted || project.helicities.size() != (restricted ? 2u : 4u) ||
            !project.exact_zero_helicities.empty())
            throw std::runtime_error("Incomplete photon helicity fixture");
        if (project.integration_multiplicities != std::vector<size_t>(project.helicities.size(), 1))
            throw std::runtime_error("Incoming photon helicities must remain independent in the integral");
        std::ifstream generated(path / "process.cpp");
        const std::string code{std::istreambuf_iterator<char>(generated), {}};
        const auto start = code.find("::fixed_helicity_spin_sum(");
        if (!project.has_fixed_helicity_spin_sum || start == std::string::npos ||
            code.find("fixed[2] = 0;", start) == std::string::npos ||
            code.find("fixed[3] = 0;", start) == std::string::npos)
            throw std::runtime_error("Expected a fixed photon sum over both massive vector spins");
        const auto dispatch = std::regex_replace(code.substr(start), std::regex(R"(\s+)"), " ");
        for (size_t i = 0; i < project.helicities.size(); ++i) {
            const auto& h = project.helicities[i];
            const auto row = "if (fixed == Spins{" + std::to_string(h[0]) + ", " + std::to_string(h[1]) +
                             ", 0, 0}) { result += tensor_spin_sum_" + std::to_string(i) + "(); return result;";
            if (dispatch.find(row) == std::string::npos)
                throw std::runtime_error("Photon helicity does not dispatch to its own unaveraged tensor sum");
        }
    }
}

void check_model_widths(const fs::path& directory, const model& sm, spinas_export_options options) {
    // The same mass symbol labels different channels. Only the implicit
    // propagators should acquire an editable model width.
    const std::vector<std::string> legs(4, "h"), masses(4, sm.particle("h").mass);
    options.name = "model_widths";
    for (auto style : {spinas_code_style::optimized, spinas_code_style::readable}) {
        options.code_style = style;
        for (bool override_zero : {false, true}) {
            const auto path = directory / (style == spinas_code_style::optimized ? "fast" : "text")
                                        / (override_zero ? "stable" : "unstable");
            const std::string den = "PropDen[Mom[Multiparticle[1,2]]," + sm.particle("Z").mass +
                                    (override_zero ? ",0]" : "]");
            const auto project = write_spinas_process(path, sm, {{legs, amp_expression(den, masses)}}, options);
            const std::map<std::string, double> expected{{"23", 2.4955}, {"24", 2.14}, {"6", 1.42}, {"25", .003}};
            if (project.particle_width_defaults != expected)
                throw std::runtime_error("Missing SM decay-card defaults");
            if (project.width_parameters.size() != (override_zero ? 0u : 1u))
                throw std::runtime_error("Incorrect implicit or explicit propagator width");
            if (!override_zero) {
                const auto slot = project.width_parameters.front();
                if (project.parameter_names.at(slot) != "wZ" ||
                    std::abs(project.parameter_defaults.at(slot) - 2.4955) > 1e-12)
                    throw std::runtime_error("Missing adjustable Z width or wrong default");
                std::ifstream generated(path / "process.cpp");
                const std::string code{std::istreambuf_iterator<char>(generated), {}};
                if (code.find("widths_enabled ? cdouble(0, 1)") == std::string::npos)
                    throw std::runtime_error("Expected a switchable imaginary part in the propagator");
            }
        }
    }
}

void check_propagator_sums(const fs::path& directory, const model& sm, spinas_export_options options) {
    // Nonstandard beams. The first two channels admit shorter subsets,
    // despite opposite overall signs. Preserve ties, differences,
    // repeated indices, signed insertions and the width contribution.
    options.name = "short_channel";
    options.incoming = {1, 4};
    const std::vector<std::string> legs(6, "h"), masses(6, sm.particle("h").mass);
    const std::string expression =
        "Times[PropDen[Mom[Multiparticle[1,2,3,6]],125,2],"
        "PropDen[Times[-1,Mom[Multiparticle[1,2,4,5]]],7],"
        "PropDen[Mom[Multiparticle[2,3,6]],4],"
        "PropDen[Plus[Mom[Multiparticle[1,2,4]],Times[-1,Mom[6]]],5],"
        "PropDen[Mom[Multiparticle[1,1,2,3,5]],6],"
        "SpinorTrace[Mom[Multiparticle[1,2,4,6]],Mom[2]]]";
    write_spinas_process(directory, sm, {{legs, amp_expression(expression, masses)}}, options);
    std::ifstream generated(directory / "process.cpp");
    const std::string code{std::istreambuf_iterator<char>(generated), {}};
    if (code.find("momenta, {-4, 5}") == std::string::npos ||
        code.find("momenta, {-1, 2, -3, -6}") != std::string::npos ||
        code.find("momenta, {-3, -6}") == std::string::npos ||
        code.find("momenta, {1, -2, 4, -5}") != std::string::npos ||
        code.find("momenta, {-1, 2, -4, -6}") == std::string::npos ||
        code.find("momenta, {2, -3, -6}") == std::string::npos ||
        code.find("momenta, {-1, 2, -4, 6}") == std::string::npos ||
        code.find("momenta, {-1, -1, 2, -3, 5}") == std::string::npos ||
        code.find("widths_enabled ? cdouble(0, 1)") == std::string::npos)
        throw std::runtime_error("Invalid complementary propagator or width");
}

// A product of four structure constants is the color part of a six-leg
// cubic tree. Reversing one ordered triple reverses the entire tensor.
void check_shared_color_program(const fs::path& directory, const model& sm, spinas_export_options options) {
    options.name = "shared_colors";
    const std::vector<std::string> masses(6, "0");
    const std::string left = "ColorStructure[ColorIndex[1],ColorIndex[2],a]";
    const std::string reversed = "ColorStructure[ColorIndex[2],ColorIndex[1],a]";
    const std::string right = "ColorStructure[ColorIndex[3],ColorIndex[4],b],"
                              "ColorStructure[ColorIndex[5],ColorIndex[6],c],ColorStructure[a,b,c]";
    const auto zero = "Times[Plus[" + left + "," + reversed + "]," + right + "]";
    const auto nonzero = "Times[" + left + "," + right + ",MomProd[1,2]]";
    const std::vector<std::string> like(6, "G.+");
    auto mixed = like;
    mixed.back() = "G.-";
    options.fixed_helicities = {{0,2},{1,2},{2,2},{3,2},{4,2}};
    const auto project = write_spinas_process(directory, sm,
        {{like, amp_expression(zero, masses)}, {mixed, amp_expression(nonzero, masses)}}, options);
    if (project.helicities.size() != 2 ||
        project.exact_zero_helicities != std::vector<std::vector<int>>{{2,2,2,2,2,2}})
        throw std::runtime_error("Color orientation or symbolic zero lost in shared projection");
    std::ifstream generated(directory / "process.cpp");
    const std::string code{std::istreambuf_iterator<char>(generated), {}};
    if (code.find("summed_color(") == std::string::npos || code.find("fixed_color(") == std::string::npos)
        throw std::runtime_error("Expected both shared color lookups");
    if (code.find("color_profiles[]") != std::string::npos || code.find("color_line") == std::string::npos ||
        code.find("ldouble(648.0L) * std::norm(b[0]") == std::string::npos)
        throw std::runtime_error("Expected a direct six-adjoint Gram sum and compact fixed-color lines");
}

void check_open_currents() {
    Algebra tree;
    for (bool probe_on_left : {false, true}) {
        std::vector<Id> sums;
        for (int probe = 6; probe <= 10; ++probe) {
            std::vector<Id> terms;
            for (int source = 1; source <= 4; ++source) {
                auto spinor = [&](int i) {
                    return tree.parse("Spinor[\"Spin\",\"Angle\"," + std::to_string(i) + "]");
                };
                auto left = spinor(probe_on_left ? probe : source);
                auto right = spinor(probe_on_left ? source : probe);
                terms.push_back(tree.parse("SpinorChain[" + tree.format(left) + ",Mom[2],Mom[3]," +
                                           tree.format(right) + "]"));
            }
            sums.push_back(tree.add(terms));
        }
        auto currents = spinas_detail::find_open_currents(tree, tree.mul(sums));
        if (currents.size() != sums.size())
            throw std::runtime_error("Missed repeated weighted Weyl sums");
        for (auto sum : sums)
            if (currents.at(sum).probe_on_left != probe_on_left || currents.at(sum).terms.size() != 4)
                throw std::runtime_error("Incorrect probe orientation or truncated Weyl sum");
        if (!spinas_detail::find_open_currents(tree, sums.front()).empty())
            throw std::runtime_error("Isolated Weyl sum has no reusable probes");
    }
}
void check_spin_schedule() {
    // v2 is a two-spin current. It must survive both choices of spin 5.
    const std::vector<std::string> rhs{
        "chains[0][indices[1][0] > 0]", "chains[1][indices[3][0] > 0]",
        "v0 + v1", "v2 * v1", "v3 + v2", "v4 * chains[2][indices[5][0] > 0]", "(v5)"};
    auto plan = spinas_detail::schedule_spins(rhs, {1,3,5});
    spinas_detail::spin_work work({0, 1, 1, 2});
    if (work.columns != 16 || work.projections != 12)
        throw std::runtime_error("Confused symmetric vector projections with spinor assignments");
    if (plan.legs.back() != 5 || plan.stage[2] != 2 || plan.stage[4] != 2 ||
        plan.shared[4] < 0 || plan.assignments >= rhs.size()*8 ||
        spinas_detail::scheduled_rhs(rhs[5], plan, 3).find("shared[") != 0)
        throw std::runtime_error("Failed to preserve a multi-spin current across the spectator loop");

    // v2 and v3 cross the block boundary within stage 2. v4 already
    // crosses to stage 3. A tight budget must leave the plan intact.
    const auto original = plan;
    if (spinas_detail::split_spin_stages(plan, rhs, plan.shared_count, 3) ||
        plan.shared != original.shared || plan.shared_count != original.shared_count)
        throw std::runtime_error("A rejected split changed the spin workspace");
    if (spinas_detail::split_spin_stages(plan, rhs, plan.shared_count + 2, 3) != 3 ||
        plan.shared_count != original.shared_count + 2 || plan.shared[2] == plan.shared[3] ||
        plan.shared[2] < 0 || plan.shared[3] < 0 || plan.shared[4] != original.shared[4] ||
        spinas_detail::scheduled_rhs(rhs[4], plan, 2, 3) !=
            "shared[" + std::to_string(plan.shared[3]) + "] + shared[" + std::to_string(plan.shared[2]) + "]" ||
        spinas_detail::scheduled_rhs(rhs[3], plan, 2).find("v1") != 0)
        throw std::runtime_error("Split stage lost a dependency or changed operand order");
}
} // namespace
int main(int argc, char** argv) {
    try {
        if (argc < 3 || argc > 4)
            throw std::invalid_argument("usage: test_spinas_export MODELS EXPORT_TEMPLATES [OUTPUT]");
        check_color_tensors();
        check_spin_schedule();
        check_tensor_accumulation();
        check_tensor_budget();
        check_open_currents();
        model m(argv[1], 4);
        std::vector<spinas_component> family;
        std::vector<std::string> masses{m.particle("e").mass, m.particle("E").mass, "0", "0"};
        Algebra a(&m.algebra());
        for (auto& v : m.vertices()) {
            if (v.legs.size() == 4 && v.legs[2].substr(0, 2) == "A.")
                family.push_back({v.legs, amp_expression(a.format(a.mul({v.factor, v.expression})), masses)});
        }
        spinas_export_options opts;
        opts.name = "eeAA";
        opts.runtime_directory = argv[2];
        opts.overwrite = true;
        const fs::path directory =
            argc == 4 ? fs::path(argv[3])
                      : fs::temp_directory_path() /
                            ("hepcat-spinas-export-" +
                             std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        auto project = write_spinas_process(directory, m, family, opts);
        if (project.helicities.size() != 4 || !project.complete_helicities ||
            project.normalization != 0.125 || project.symmetry_factor != 0.5 ||
            project.pdgs != std::vector<int>{11, -11, 22, 22} || project.mass_parameter_pdgs.at("Me") != 11)
            throw std::runtime_error("incorrect eeAA process metadata");
        if (project.integration_multiplicities != std::vector<size_t>{1,2,0,1})
            throw std::runtime_error("The final photon pair must have three integrated helicity classes");
        // Test the large-family decision on a tiny process. The archived
        // graph and native source must expose the same physical states.
        auto graph_options=opts;
        graph_options.graph_leaf_threshold=1;
        const auto graph=write_spinas_process(directory/"graph",m,family,graph_options);
        if (project.numerical_method!=NumericalMethod::Compiled ||
            graph.numerical_method!=NumericalMethod::Graph ||
            graph.helicities!=project.helicities || graph.normalization!=project.normalization ||
            !graph.has_fixed_helicity_spin_sum || !fs::file_size(graph.directory/"process.hcg") ||
            !fs::exists(graph.directory/"numerical_projection.hpp"))
            throw std::runtime_error("Automatic spinor graph export lost process metadata or data");
        graph_options.numerical_method=NumericalMethod::Compiled;
        if (write_spinas_process(directory/"forced",m,family,graph_options).numerical_method!=
            NumericalMethod::Compiled)
            throw std::runtime_error("Forced native export ignored");
        // Exercise the normal large-family build layout on a small physical process.
        auto split_options = opts;
        split_options.compilation_unit_bytes = 1;
        auto split_directory = directory / "split";
        auto split = write_spinas_process(split_directory, m, family, split_options);
        auto contents = [](const fs::path& path) {
            std::ifstream file(path);
            return std::string(std::istreambuf_iterator<char>(file), {});
        };
        const auto split_source = contents(split_directory / "process.cpp");
        if (split.helicities != project.helicities ||
            contents(directory / "CMakeLists.txt").find("process_unit_") != std::string::npos ||
            contents(split_directory / "CMakeLists.txt").find("foreach(unit RANGE 0 4)") == std::string::npos)
            throw std::runtime_error("expected separate build units for four helicity functions");
        for (int i = 0; i <= 4; ++i)
            if (split_source.find("|| HEPCAT_PROCESS_UNIT == " + std::to_string(i) + "\n") == std::string::npos)
                throw std::runtime_error("missing helicity build unit");
        auto readable_options = opts;
        readable_options.code_style = spinas_code_style::readable;
        const auto readable_directory = directory / "readable";
        const auto readable = write_spinas_process(readable_directory, m, family, readable_options);
        std::ifstream readable_source(readable_directory / "process.cpp");
        const std::string readable_code{std::istreambuf_iterator<char>(readable_source), {}};
        if (readable.helicities != project.helicities || readable.normalization != project.normalization ||
            readable_code.find("// Twice the external spin/helicity labels:") == std::string::npos)
            throw std::runtime_error("readable export must preserve the process and label its helicities");
        if (readable_code.find("spinas::sproduct(ANGLE, &p1, &p2)") == std::string::npos ||
            readable_code.find("a12a.v(ds1, ds2)") == std::string::npos ||
            readable_code.find("::amp_plus_minus(") == std::string::npos ||
            readable_code.find("pDen_p1_minus_p3") == std::string::npos ||
            std::regex_search(readable_code, std::regex(R"(chains\[|invariants\[|\bv[0-9]+\b)")))
            throw std::runtime_error("readable eeAA must use named SPINAS products and direct formulas");
        check_automatic_export(directory / "automatic-choice", model(argv[1], 1), opts);
        check_color_export(directory / "color-flows", model(argv[1], 1), opts);
        check_tensor_spin_sum(directory / "mixed-spins", model(argv[1], 1), opts);
        check_fixed_helicity_spin_sum(directory / "aaWW", model(argv[1], 2, "SM", 4), opts);
        check_shared_color_program(directory / "shared-colors", model(argv[1], 1), opts);
        check_model_widths(directory / "model-widths", model(argv[1], 1), opts);
        check_propagator_sums(directory / "short-channel", model(argv[1], 1), opts);
        auto subset = family;
        subset.pop_back();
        try {
            write_spinas_process(directory / "invalid", m, subset, opts);
            throw std::runtime_error("accepted missing independent photon helicities");
        } catch (const std::invalid_argument&) {
        }
        opts.fixed_helicities = {{2, 2}, {3, 2}};
        auto selected = write_spinas_process(directory / "polarized", m, {family.front()}, opts);
        if (selected.complete_helicities || selected.helicities.size() != 1)
            throw std::runtime_error("incorrect fixed-helicity metadata");
        // Exercise a broad sum with different product lengths and a repeated
        // spin tensor. It must compile to bounded loops across several blocks.
        auto polynomial = family.front();
        const auto tensor = a.parse(polynomial.expression.str());
        const auto invariant = a.parse("MomProd[1,3]");
        std::vector<Id> terms;
        for (int j = 1; j <= 520; ++j) {
            const auto scale = a.pow(a.add({invariant, a.integer(j)}), -1);
            terms.push_back(j % 2 ? a.mul({tensor, scale}) : a.mul({a.integer(-1), tensor, scale}));
        }
        polynomial.expression = amp_expression(a, a.add(std::move(terms)), masses);
        const auto wide_dir = directory / "wide";
        write_spinas_process(wide_dir, m, {polynomial}, opts);
        std::ifstream wide(wide_dir / "process.cpp");
        std::string wide_code((std::istreambuf_iterator<char>(wide)), {});
        if (wide_code.find("accumulate_products(total, first, operands, terms);") == std::string::npos)
            throw std::runtime_error("wide polynomial was expanded into straight-line code");
        // A compound mass/width must compile in set_momenta, where the
        // propagator lives. It cannot reference a helicity-branch temporary.
        auto unstable = family.front();
        unstable.expression =
            amp_expression("Times[" + unstable.expression.str() +
                               ",Power[PropDen[Mom[Multiparticle[1,2]],Plus[1,Me],Times[2,Me]],-1]]",
                           masses);
        auto unstable_dir = directory / "finite-width";
        write_spinas_process(unstable_dir, m, {unstable}, opts);
        std::ifstream generated(unstable_dir / "process.cpp");
        std::string code((std::istreambuf_iterator<char>(generated)), {});
        auto before = code.find("::set_momenta("), after = code.find("\n}", before);
        if (before == std::string::npos || after == std::string::npos)
            throw std::runtime_error("generated set_momenta is missing");
        auto body = code.substr(before, after - before);
        if (body.find("widths_enabled ? cdouble(0, 1)") == std::string::npos ||
            std::regex_search(body, std::regex("\\bv[0-9]+\\b|\\bScalar\\b")))
            throw std::runtime_error("invalid finite-width cache expression");
        if (argc == 3)
            fs::remove_all(directory);
        std::cout << "Native SPINAS family emission passed.\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
