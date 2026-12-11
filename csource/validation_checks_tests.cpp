#include "amplitude.hpp"
#include "validation_color.hpp"
#include "validation_checks.hpp"
#include <algorithm>
#include <iostream>
#include <stdexcept>

using namespace hepcat;
namespace {
void require(const std::vector<builtin_check>& rows, const std::string& kind, check_outcome status) {
    auto i = std::find_if(rows.begin(), rows.end(),
                          [&](const auto& row) { return row.kind == kind && row.status == status; });
    if (i != rows.end())
        return;
    for (auto& r : rows)
        std::cerr << r.kind << ' ' << r.label << ' ' << r.detail << '\n';
    throw std::runtime_error("missing expected " + kind + " outcome");
}
std::string bracket(int a, int b, const std::string& ch) {
    auto spin = [&](int p) { return "Spinor[\"Helicity\",\"" + ch + "\"," + std::to_string(p) + "]"; };
    return "SpinorChain[" + spin(a) + "," + spin(b) + "]";
}
} // namespace
int main() {
    const std::vector<std::string> masses(4, "0");
    amplitude amp(masses);
    const std::string p = "PropDen[Mom[Multiparticle[1,2]],0]", inv = "Power[" + p + ",-1]";
    const std::string extra = "Power[PropDen[Mom[Multiparticle[1,3]],0],-1]";
    amp.add_factorization_product("Times[-1," + inv + "]", {{1, 2}, "0"});
    auto check = [&](std::string expr, int bound = 4) {
        return native_builtin_checks(amp, amp_expression(expr, masses), bound, {}, 4, 1, 89);
    };
    auto valid = check(inv, -2);
    require(valid, "Physical", check_outcome::pass);
    // Adding an unlisted pole exercises both a passing physical cut and a
    // failing extra cut. Worker count must preserve their evidence and order.
    const amp_expression two_channels("Plus[" + inv + "," + extra + "]", masses);
    const auto serial = native_builtin_checks(amp, two_channels, 4, {}, 4, 1, 89, {}, 1);
    const auto parallel = native_builtin_checks(amp, two_channels, 4, {}, 4, 1, 89, {}, 2);
    if (serial.size() != parallel.size()) throw std::runtime_error("Changed cut inventory");
    for (std::size_t i = 0; i < serial.size(); ++i) {
        const auto& x = serial[i];
        const auto& y = parallel[i];
        if (x.label != y.label || x.kind != y.kind || x.status != y.status ||
            x.samples != y.samples || x.detail != y.detail)
            throw std::runtime_error("Parallel cut report differs from serial report");
    }
    require(valid, "HighEnergy", check_outcome::pass);
    require(valid, "Spurious", check_outcome::pass);
    require(check("Times[-1," + inv + "]"), "Physical", check_outcome::fail);
    require(check("Plus[" + inv + "," + extra + "]"), "Spurious", check_outcome::fail);
    require(check("Plus[" + inv + ",Mandelstahm[2,4]]", 0), "HighEnergy", check_outcome::fail);
    const auto angle = bracket(1, 2, "Angle"), square = bracket(1, 2, "Square");
    // 1/(<12>[12]) = -1/s12. Neither explicit bracket alone classifies this denominator.
    auto bracket_physical = check("Times[-1,Power[" + angle + ",-1],Power[" + square + ",-1]]", -2);
    require(bracket_physical, "Spurious", check_outcome::pass);
    require(bracket_physical, "Physical", check_outcome::pass);
    // A genuine extra pole, including one whose proper fraction begins only at z^-8.
    const auto other = bracket(1, 3, "Angle");
    require(check("Plus[" + inv + ",Power[" + other + ",-8]]"), "Spurious", check_outcome::fail);
    // An uncancelled scalar sum in a denominator has no propagator assignment.
    require(check("Power[Plus[1,Mandelstahm[1,2]],-1]"), "Spurious", check_outcome::fail);
    auto denom = "Plus[1," + angle + "]";
    require(check("Plus[Power[" + denom + ",-1],Times[" + angle + ",Power[" + denom + ",-1]]]"), "Spurious",
            check_outcome::pass);
    // A gluon exchange expressed either as generators or as two delta flows
    // must match in every external-color component. Flipping the subleading
    // singlet flow preserves the octet exchange but changes the residue.
    const std::string c1 = "ColorIndex[1]", c2 = "ColorIndex[2]", c3 = "ColorIndex[3]", c4 = "ColorIndex[4]";
    auto delta = [](std::string i, std::string j) { return "ColorDelta[" + i + "," + j + "]"; };
    const std::string generators =
        "Times[ColorGenerator[" + c1 + "," + c2 + ",a],ColorGenerator[" + c3 + "," + c4 + ",a]]";
    auto flows = [&](std::string coefficient) {
        return "Plus[Times[Rational[1,2]," + delta(c1, c4) + "," + delta(c3, c2) + "],Times[" + coefficient +
               "," + delta(c1, c2) + "," + delta(c3, c4) + "]]";
    };
    amplitude quarks(masses);
    quarks.add_factorization_product("Times[-1," + generators + "," + inv + "]", {{1, 2}, "0"});
    auto check_color = [&](const std::string& value, const std::vector<int>& reps) {
        return native_builtin_checks(quarks, amp_expression("Times[" + value + "," + inv + "]", masses), 0,
                                     {}, 4, 1, 73, reps);
    };
    const std::vector<int> reps{3, -3, 3, -3};
    Algebra colors;
    // Six adjoint legs have 8^6 color assignments. Compare the sparse map
    // with a direct contraction, including zero entries, before using it for
    // the exact spanning projections and the spin/color sum.
    {
        const std::vector<int> adjoints(6,8);
        auto f = [&](const std::string& i, const std::string& j, const std::string& k) {
            return colors.parse("ColorStructure[" + i + "," + j + "," + k + "]");
        };
        std::vector<Id> factors{f(c1,c2,"a"),f("b",c3,"a"),f("b",c4,"c"),
                                f("ColorIndex[5]","ColorIndex[6]","c")};
        const validation_detail::color_network network(colors,adjoints,factors);
        const auto support = network.adjoint_support(adjoints);
        if (!support || support->empty()) throw std::runtime_error("no sparse adjoint support");
        const Id root = colors.mul(factors);
        auto swapped = factors;
        swapped.front() = f(c2,c1,"a");
        const auto opposite = colors.mul(swapped);
        const validation_detail::fundamental_color_projections six(colors,adjoints);
        const auto projected = six.components({root,opposite});
        const auto independent = six.independent_components({root,opposite,colors.integer(0)});
        if (independent.size()!=1 || projected.assignment_component.size()!=(1u<<18) ||
            independent[0][2]!=colors.integer(0))
            throw std::runtime_error("incorrect six-adjoint projection rank or coverage");
        auto current = support->begin();
        for (std::size_t code=0; code<projected.assignment_component.size(); ++code) {
            const int value = current!=support->end() && current->first==code ? (current++)->second : 0;
            const auto& row = projected.components.at(projected.assignment_component.at(code));
            if (row[0]!=colors.integer(value) || row[1]!=colors.integer(-value))
                throw std::runtime_error("color orientation or external assignment changed");
            if (code%257==0 || (value && code%113==0)) {
                std::vector<int> assignment(6);
                for (int leg=0;leg<6;++leg) assignment[leg]=(code>>(3*leg))&7;
                if (network(assignment)!=validation_detail::color_number(value))
                    throw std::runtime_error("sparse and direct SU(3) contractions disagree");
            }
        }
        if (current!=support->end()) throw std::runtime_error("color assignment outside table");
        const validation_detail::color_network loop(colors,adjoints,
            {f("a","b","c"),f("a","b","c")});
        if (loop.adjoint_support(adjoints)) throw std::runtime_error("accepted a color loop as a tree");
    }
    validation_detail::fundamental_color_projections project(colors, reps);
    const std::vector<Id> flows_to_check{colors.parse(generators), colors.parse(flows("Rational[-1,6]")),
        colors.parse("Times[" + delta(c1,c2) + "," + delta(c3,c4) + "]")};
    const auto span=project.independent_components(flows_to_check);
    const auto all=project.project(flows_to_check);
    if (span.size()!=2 || all.size()<=span.size() ||
        std::any_of(span.begin(),span.end(),[&](const auto& row) {
            return std::find(all.begin(),all.end(),row)==all.end() || row[0]!=row[1];
        })) throw std::runtime_error("Exact spanning colors must be physical assignments of both singlet flows");
    require(check_color(flows("Rational[-1,6]"), reps), "Physical", check_outcome::pass);
    require(check_color(flows("Rational[1,6]"), reps), "Physical", check_outcome::fail);
    require(check_color(generators, {}), "Physical", check_outcome::unresolved);

    // Seed 4 has p1.p3 = -5/3 at the first chart and 689/400 at its
    // next same-branch retry. Only the crossed color component has this
    // accidental second pole. The regular component must keep the first draw.
    const std::vector<std::string> massive(4, "1");
    const auto direct = "Times[" + delta(c1, c2) + "," + delta(c3, c4) + "]";
    const auto crossed = "Times[" + delta(c1, c4) + "," + delta(c3, c2) + "]";
    const auto regular = "Plus[" + direct + ",Times[-1," + crossed + "]]";
    const auto tuned = "Times[" + crossed + ",Power[Plus[MomProd[1,3],Rational[5,3]],-1]]";
    amplitude retry(massive);
    retry.add_prepared_factorization_product("Times[-1," + inv + ",Plus[" + regular + "," + tuned + "]]",
                                             {{1, 2}, "0"});
    auto two_colors = [&](const std::string& value) {
        const auto formula = "Times[" + inv + ",Plus[Times[" + value + "," + regular + "]," + tuned + "]]";
        const auto rows = native_builtin_checks(retry, amp_expression(formula, massive), 0, {}, 4, 1, 4, reps, 1);
        for (const auto& row : rows) {
            if (row.kind == "Physical") return row;
        }
        throw std::runtime_error("missing two-color cut");
    };
    const auto good = two_colors("1");
    const auto bad = two_colors("Plus[1,MomProd[1,3],Rational[-689,400]]");
    if (good.status != check_outcome::pass || good.samples != 8 ||
        bad.status != check_outcome::fail || bad.samples != 1 ||
        bad.detail.find("-4067/1200 (2 independent color projections)") == std::string::npos)
        throw std::runtime_error("A singular color projection changed a sibling's residue or retry sequence");

    amplitude no_data(masses);
    require(native_builtin_checks(no_data, amp_expression("0", masses), 0), "Physical",
            check_outcome::unresolved);
    std::cout << "Independent validation of signed cuts, growth and denominator cancellation passed.\n";
}
