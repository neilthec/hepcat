// Independent spinor, momentum and singularity checks on conserved cut charts.
#include "modular_fit.hpp"
#include "residue.hpp"

#include <iostream>
#include <stdexcept>

using namespace hepcat;

namespace {
std::vector<mpq_class> regular(const Algebra& a, const numerator_shell& cut, const std::vector<Id>& row,
                               std::size_t branch) {
    for (std::size_t i = branch; i < branch + 256; i += 4) {
        try {
            return residue_sample(a, cut, row, i);
        } catch (const residue_singular&) {
        }
    }
    throw std::runtime_error("no regular cut point on requested branch");
}
void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
} // namespace
int main() {
    // Two tensor coefficients share three independent kinematic weights.
    // An inconsistent dependent row can fail in just the second output.
    fit_detail::modular_system shared(3, 2);
    require(shared.add_row({1, 1, 0, 3, 1}) && shared.add_row({0, 1, 0, 2, 3}) &&
            shared.add_row({1, 0, 1, 0, 2}), "shared parameter matrix");
    require(shared.solution(0) == std::vector<mpq_class>({1, 2, -1}) &&
            shared.solution(1) == std::vector<mpq_class>({-2, 3, 4}), "independent fitted coefficients");
    require(!shared.add_row({0, 1, 0, 2, 4}), "inconsistent second tensor accepted");

    Algebra a;
    Id m = a.atom("m"), zero = a.integer(0);
    auto spin = [&](int i, bool angle, bool massive) {
        return a.call("Spinor", {a.atom(massive ? "\"Spin\"" : "\"Helicity\""),
                                 a.atom(angle ? "\"Angle\"" : "\"Square\""), a.integer(i)});
    };
    auto mom = [&](int i) { return a.call("Mom", {a.integer(i)}); };
    auto chain = [&](std::initializer_list<Id> word) { return a.call("SpinorChain", word); };
    auto den = [&](int i, int j, Id mass) {
        return a.call("PropDen",
                      {a.call("Mom", {a.call("Multiparticle", {a.integer(i), a.integer(j)})}), mass});
    };
    auto pole = [&](Id num, Id d) { return a.mul({num, a.pow(d, -1)}); };
    a.setKinematics({m, m, zero, zero}, {});
    Id d = den(1, 3, m), q = den(2, 4, m);
    auto l = spin(1, true, true), r = spin(2, false, true);
    auto schouten = [&](bool angle) {
        auto br = [&](int i, int j) { return chain({spin(i, angle, i <= 2), spin(j, angle, j <= 2)}); };
        return a.add({a.mul({br(1, 2), br(3, 4)}), a.mul({br(1, 4), br(2, 3)}),
                      a.mul({a.integer(-1), br(1, 3), br(2, 4)})});
    };
    Id pSum =
        a.add({chain({l, mom(1), r}), chain({l, mom(2), r}), chain({l, mom(3), r}), chain({l, mom(4), r})});
    Id sqr = a.pow(a.integer(2), 2);
    auto pi = a.parse("Power[2,Rational[1,2]]"), im = a.atom("I");
    for (unsigned i = 0; i < 12; ++i) {
        auto row = regular(a, {{1, 3}, "m"},
                           {a.pow(d, -1), a.pow(q, -1), a.pow(den(1, 4, m), -1), pole(schouten(true), d),
                            pole(schouten(false), d), pole(pSum, d), pole(chain({l, mom(1), r}), d),
                            pole(a.mul({m, chain({spin(1, false, true), r})}), d),
                            pole(a.mul({pi, pi, im, im}), d), pole(sqr, d)},
                           i);
        require(row[0] == 1 && row[1] == 1 && row[2] == 0, "complementary and unrelated propagators");
        require(row[3] == 0 && row[4] == 0 && row[5] == 0, "Schouten and conservation");
        require(row[6] == row[7], "massive Dirac sign");
        require(row[8] == -2 && row[9] == 4, "exact algebraic coefficients");
    }
    size_t compared = 0;
    for (size_t sample = 0; compared < 12 && sample < 256; ++sample) {
        try {
            const auto k = chain({l, mom(3), r});
            std::vector<Id> columns{a.mul({pi, im, k, a.pow(d, -1)}), a.mul({k, m, pi, a.pow(d, -1)}),
                                    a.pow(q, -1), a.mul({im, k, k, a.pow(q, -1)})};
            // Regular terms do not change a simple residue. Equal-order
            // terms must add coherently, including cancellation across
            // complementary descriptions of the same propagator.
            columns.push_back(a.add({k,columns[0],columns[1]}));
            columns.push_back(a.add({k,pole(im,d),pole(a.mul({a.integer(-1),im}),q)}));
            columns.push_back(a.mul({a.add({k,im}), columns.back()}));
            auto p12 = a.call("Mom", {a.call("Multiparticle", {a.integer(1), a.integer(2)})});
            for (bool chirality : {false, true}) {
                auto left = spin(1, chirality, true), right = spin(2, chirality, true);
                auto other = spin(2, !chirality, true);
                columns.push_back(pole(chain({left, p12, mom(4), right}), d));
                columns.push_back(pole(chain({left, mom(4), p12, mom(3), other}), d));
            }
            auto exact = residue_sample(a, {{1, 3}, "m"}, columns, sample, {});
            auto modular = modular_residue_sample(a, {{1, 3}, "m"}, columns, sample, {});
            for (size_t i = 0; i < columns.size(); ++i)
                require(fit_detail::modular_system::field(exact[i]) == modular[i],
                        "modular tensor row differs from exact residue");
            ++compared;
        } catch (const residue_singular &) {
        }
    }
    require(compared == 12, "insufficient modular validation charts");
    // The same inverse propagator is written in two different ways. Its
    // vanishing constant term removes one pole and its derivative is one.
    auto hidden_d = a.add({a.parse("Mandelstahm[1,3]"), a.mul({a.integer(-1), a.pow(m,2)})});
    auto momentum_d = a.add({a.parse("Power[Mom[Multiparticle[1,3]],2]"), a.mul({a.integer(-1), a.pow(m,2)})});
    for(unsigned i=0; i<4; ++i) {
        auto row=regular(a,{{1,3},"m"},{a.mul({hidden_d,a.pow(d,-2)}),a.mul({momentum_d,a.pow(d,-2)}),a.pow(d,-1)},i);
        require(row[0]==1 && row[1]==row[2], "normalized double-pole derivative");
    }
    // A large regular background cannot alter a simple residue, or suppress
    // the derivative required when two descriptions of a double pole cancel.
    std::vector<Id> background;
    Id numerator = chain({l, mom(3), r});
    for (int i = 1; i <= 512; ++i)
        background.push_back(a.mul({numerator, a.add({m, a.integer(i)})}));
    Id regular_background = a.add(background);
    require(a.cost(regular_background) > 4096, "large-residue fixture size");
    auto mixed = a.add({regular_background, pole(a.integer(7), d)});
    auto derivative = a.add({regular_background, a.mul({hidden_d, a.pow(d, -2)})});
    auto large_row = regular(a, {{1, 3}, "m"}, {mixed, derivative}, 0);
    require(large_row[0] == 7 && large_row[1] == 1, "large sum Laurent coefficients");
    a.setKinematics({zero, zero, zero, zero}, {});
    Id angle = chain({spin(1, true, false), spin(2, true, false)});
    Id square = chain({spin(1, false, false), spin(2, false, false)});
    auto massless = den(1, 2, zero);
    unsigned collinear_samples = 0;
    for (unsigned i = 0; i < 64 && collinear_samples < 8; ++i) {
        try {
            std::vector<Id> columns{a.pow(angle, -1), a.pow(square, -1),
                                    pole(angle, massless), pole(square, massless)};
            auto exact = residue_sample(a, {{1, 2}, "0"}, columns, i, {});
            auto modular = modular_residue_sample(a, {{1, 2}, "0"}, columns, i, {});
            for (std::size_t j = 0; j < columns.size(); ++j)
                require(modular[j] == fit_detail::modular_system::field(exact[j]),
                        "modular collinear bracket lost its order or sign");
            ++collinear_samples;
        } catch (const residue_singular&) {}
    }
    require(collinear_samples == 8, "insufficient modular collinear samples");
    bool sawAngle = false, sawSquare = false;
    for (unsigned i = 0; i < 12; ++i) {
        auto row = regular(a, {{1, 2}, "0"},
                           {a.pow(angle, -1), pole(square, massless), a.pow(square, -1), pole(angle, massless),
                            a.pow(a.mul({angle, square}), -1),
                            a.pow(a.call("MomProd", {a.integer(1), a.integer(2)}), -1)},
                           i);
        require(row[0] == -row[1] && row[2] == -row[3] && row[4] == -1 && row[5] == 2,
                "chiral and physical propagator residues");
        sawAngle |= row[0] != 0;
        sawSquare |= row[2] != 0;
    }
    require(sawAngle && sawSquare, "both collinear branches");
    a.setKinematics({m, m, m, m}, {});
    // All four external legs are massive. At the {1,2} massless cut
    // D = (p1+p2)^2 = 2*m^2+2*p1.p2. Writing D/D^2 forces the
    // derivative to maintain every external shell and the spin basis.
    Id pair_dot = a.call("MomProd", {a.integer(1), a.integer(2)});
    Id invariant = a.mul({a.integer(2), a.add({a.pow(m, 2), pair_dot})});
    Id external_bracket = chain({spin(1, true, true), spin(3, true, true)});
    for (unsigned i = 0; i < 8; ++i) {
        auto row = regular(
            a, {{1, 2}, "0"},
            {a.mul({invariant, a.pow(massless, -2), external_bracket}), pole(external_bracket, massless)}, i);
        require(row[0] == row[1], "all-massive transverse residue");
        // The pole is entirely implicit in the spinor-independent dot product.
        auto hidden = regular(a, {{1, 2}, "0"},
                              {pole(external_bracket, invariant), pole(external_bracket, massless)}, i);
        require(hidden[0] == hidden[1], "Laurent residue of implicit physical denominator");
    }
    // Eleven written powers of D cancel to a simple pole on external shell.
    // The adjacent example really has a double pole and must still fail.
    auto cancelled = [&](int power) {
        return a.mul({external_bracket, a.pow(invariant, power), a.pow(massless, -11)});
    };
    const auto high_order = regular(a, {{1,2}, "0"}, {cancelled(10), pole(external_bracket,massless)}, 19);
    require(high_order[0] == high_order[1], "residue after high-order on-shell cancellation");
    bool true_double = false;
    try { regular(a, {{1,2}, "0"}, {cancelled(9)}, 19); }
    catch (const residue_unsupported&) { true_double = true; }
    require(true_double, "higher-order cancellation hid a genuine double pole");
    // A second denominator can vanish accidentally at a particular point on
    // the cut. Fix it there by an exact subtraction, keeping the mass fixed.
    const numerator_shell cut{{1, 2}, "0"};
    const Id other_dot = a.call("MomProd", {a.integer(1), a.integer(3)});
    std::vector<std::pair<unsigned, mpq_class>> charts;
    for (unsigned sample = 3; sample < 128 && charts.size() < 2; sample += 4) {
        try {
            auto dot = residue_components(a, cut, {pole(other_dot, massless)}, sample, {{m, 1}})[0][0];
            if (charts.empty() || dot != charts.front().second)
                charts.emplace_back(sample, dot);
        } catch (const residue_singular&) {
        }
    }
    require(charts.size() == 2, "need two distinct regular points on the same branch");
    const Id extra = a.add({other_dot, a.exact(-charts.front().second)});
    const Id intersection = pole(a.pow(extra, -1), massless);
    bool retry_intersection = false;
    try {
        residue_components(a, cut, {intersection}, charts.front().first, {{m, 1}});
    } catch (const residue_singular&) {
        retry_intersection = true;
    }
    require(retry_intersection, "a second divisor at one cut point must retry");
    const auto sibling = residue_components(a, cut, {intersection, pole(extra, massless)}, charts.back().first, {{m, 1}});
    require(sibling[0][0] * sibling[1][0] == 1, "same-branch sample must recover the simple residue");

    // At extra == 0, D + extra^2 has derivative one along BOTH transverse
    // paths, even though its inverse has no pole at generic D == 0.
    // Two agreeing Laurent coefficients must not certify this intersection.
    const Id tangent = a.pow(a.add({massless, a.pow(extra, 2)}), -1);
    bool retry_tangent = false;
    try {
        residue_components(a, cut, {tangent}, charts.front().first, {{m, 1}});
    } catch (const residue_singular&) {
        retry_tangent = true;
    }
    require(retry_tangent, "an accidental simple pole needs a same-branch witness");
    const auto generic = residue_components(a, cut, {tangent, a.pow(invariant, -1)}, charts.back().first, {{m, 1}});
    require(generic[0][0] == 0 && generic[1][0] == 1, "a genuine implicit pole must retain its residue");

    // Visit the implicit cut pole first. A later accidental zero can make
    // its product look like a double pole, or add a false simple residue
    // that agrees on both transverse paths.
    const Id implicit = a.pow(invariant, -1);
    const Id crossed = a.raw("Times", {implicit, a.pow(extra, -1)}, true);
    const Id tangential = a.raw("Plus", {implicit, tangent}, true);
    for (Id expr : {crossed, tangential}) {
        bool retry = false;
        try {
            residue_components(a, cut, {expr}, charts.front().first, {{m, 1}});
        } catch (const residue_singular&) {
            retry = true;
        }
        require(retry, "an implicit cut pole hid a second divisor");
    }
    const auto separated = residue_components(a, cut, {crossed, tangential}, charts.back().first, {{m, 1}});
    require(separated[0] == sibling[0] && separated[1] == generic[1], "incorrect residue after separating divisors");
    bool double_sibling = false;
    try {
        residue_components(a, cut, {pole(a.pow(invariant, -2), extra)}, charts.back().first, {{m, 1}});
    } catch (const residue_unsupported&) {
        double_sibling = true;
    }
    require(double_sibling, "a generic double pole must still fail after separating a second divisor");

    bool intrinsic_double = false;
    try {
        residue_components(a, cut, {a.pow(invariant, -2)}, charts.front().first, {{m, 1}});
    } catch (const residue_unsupported&) {
        intrinsic_double = true;
    }
    require(intrinsic_double, "an implicit double pole on the entire cut must remain unsupported");
    // The next five same-branch charts for this sample have singular external
    // frames. The sixth separates a second divisor from the selected cut.
    a.setKinematics({m, m, zero, zero, zero, zero, zero}, {});
    const numerator_shell mixed_cut{{2, 3, 6}, "m"};
    const Id mixed_den = a.parse("PropDen[Mom[Multiparticle[2,3,6]],m]");
    const std::size_t sample = 17273005764789045249ULL;
    const auto dot_at_cut = residue_components(a, mixed_cut, {pole(other_dot, mixed_den)}, sample, {{m,1}})[0][0];
    const Id second_divisor = a.add({other_dot, a.exact(-dot_at_cut)});
    bool needs_regular_chart = false;
    try {
        residue_components(a, mixed_cut, {pole(a.pow(second_divisor, -1), mixed_den)}, sample, {{m,1}});
    } catch (const residue_singular&) {
        needs_regular_chart = true;
    }
    require(needs_regular_chart, "singular sibling frames must not exhaust the regular witness count");
    a.setKinematics({m, m, m, m}, {});
    // Both spellings of the external massive-vector spin slot use the
    // same coherent state as an unindexed external spinor.
    Id explicit_slot = a.parse("Spinor[\"Spin\",\"Upper\",\"Angle\",1,VectorSpinIndex[1,2]]");
    auto slots = regular(a, {{1,2},"0"}, {pole(chain({explicit_slot,spin(3,true,true)}),massless),
                                          pole(external_bracket,massless)}, 2);
    require(slots[0] == slots[1], "native external vector spin slot");
    a.setKinematics({m,m,m,m,m},{});
    Id gauge = a.parse("SpinorChain[Spinor[\"Xi\",\"Square\",922000033],"
                       "Mom[Multiparticle[1,2]],Spinor[\"Xi\",\"Angle\",\"CutPhoton\"]]");
    Id reference_pole = pole(a.pow(gauge,-1),massless);
    bool indeterminate = false;
    try { residue_components(a, {{1,2},"0"}, {reference_pole}, 44222, {{m,1}}); }
    catch (const residue_singular&) { indeterminate = true; }
    require(indeterminate, "degenerate photon reference must retry");
    const auto regular_reference = residue_components(a, {{1,2},"0"}, {reference_pole}, 44223, {{m,1}});
    require(regular_reference[0][0] != 0, "nondegenerate photon reference must retain its residue");
    // An inverse bracket with the exchanged spinor is also a gauge
    // denominator. Charts 0 and 256 sample the same collinear branch.
    a.setKinematics({m, m, zero, zero}, {});
    const Id exchange = a.parse("Spinor[\"Helicity\",\"Square\",Multiparticle[1,2]]");
    const Id xi = a.parse("Spinor[\"Xi\",\"Square\",\"CutPhoton\"]");
    for (Id gauge_bracket : {chain({xi, exchange}), chain({exchange, xi})}) {
        const Id ratio = pole(chain({spin(1, false, true), exchange}), gauge_bracket);
        const Id target = pole(ratio, massless);
        bool singular_gauge = false;
        try { residue_components(a, {{1, 2}, "0"}, {target}, 256, {{m, 1}}); }
        catch (const residue_singular&) { singular_gauge = true; }
        require(singular_gauge, "aligned internal spinor and reference must retry on the same branch");
        const auto regular = residue_components(a, {{1, 2}, "0"}, {target}, 0, {{m, 1}});
        require(regular[0][0] != 0, "regular reference bracket must keep the signed residue");
    }
    a.setKinematics({m,m,m,m},{});
    Id pair = a.call("xFactor", {a.integer(1), a.integer(2)});
    Id tilde = a.call("xTildeFactor", {a.integer(1), a.integer(2)});
    for (unsigned i = 0; i < 8; ++i) {
        auto row = regular(a, {{1, 2}, "0"}, {pole(a.mul({pair, tilde}), massless)}, i);
        require(row[0] == 1, "selected-cut x times x-tilde");
    }
    // The DAG (1+D)^(2^22) has unit value on D=0 but a very large
    // expanded tree. The last summand is essential to both assertions.
    Id large = a.add({a.integer(1),massless});
    for (int i=0;i<22;++i) large=a.raw("Times",{large,large},true);
    std::vector<Id> wide;
    for (int k=1;k<=8;++k) wide.push_back(a.raw("Times",{a.integer(k),large,a.pow(massless,-1)},true));
    const Id sum=a.raw("Plus",wide,true);
    const auto expected=pole(a.integer(36),massless);
    auto wide_row=residue_components(a,{{1,2},"0"},{sum,expected},7,{{m,1}});
    require(wide_row[0]==wide_row[1] && wide_row[0][0]==36, "streamed residue lost a summand");
    wide.back()=a.pow(massless,-2);
    bool higher=false;
    try { residue_components(a,{{1,2},"0"},{a.raw("Plus",wide,true)},7,{{m,1}}); }
    catch (const residue_unsupported&) { higher=true; }
    require(higher,"streamed residue accepted a double pole in its final summand");
    for (Id bad : {a.pow(massless, -2), a.pow(invariant, -2),
                   pole(a.call("UnknownTensor", {a.integer(1)}), massless), pole(pair, massless)}) {
        bool rejected = false;
        try {
            regular(a, {{1, 2}, "0"}, {bad}, 7);
        } catch (const residue_unsupported&) {
            rejected = true;
        }
        require(rejected, "unsupported input silently accepted");
    }
    std::cout << "Exact cut kinematics and spinor residues passed\n";
}
