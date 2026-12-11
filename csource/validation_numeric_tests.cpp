#include "chart_scalar.hpp"
#include "validation_color.hpp"
#include "validation_numeric.hpp"
#include "validation_precision.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::validation;

namespace {
void require(bool ok, const char *message) {
    if (!ok)
        throw std::runtime_error(message);
}
real product(const four_vector &p, const four_vector &q) {
    return p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3];
}
void check_chart() {
    for (const auto &m :
         std::vector<std::vector<real>>{{.01L, .01L, 0, 0}, {1, 3, 0, 4, 0}, {0, 0, 1, 3, 0, 2}}) {
        for (unsigned k = 0; k < 128; ++k) {
            auto p = sample_point(m, k);
            four_vector sum{};
            real energy = p.momenta[0][0] + p.momenta[1][0];
            for (size_t i = 0; i < m.size(); ++i) {
                auto v = p.momenta[i];
                for (size_t j = 0; j < 4; ++j)
                    sum[j] += v[j];
                require(std::abs(product(v, v) - m[i] * m[i]) < 1e-12L * energy * energy, "mass shell");
                require((v[0] > 0) == (i < 2), "incoming momentum sign");
                auto angle = p.angles[i], square = p.squares[i];
                if (m[i] == 0) {
                    require(std::abs(angle[0] * square[1] - complex(v[1], -v[2])) < 1e-12L * energy,
                            "massless Weyl frame");
                } else {
                    // Weyl equation in the same frame checks both massive spin projections and crossing.
                    spinor z{(v[0] + v[3]) * square[1] - complex(v[1], -v[2]) * square[0],
                             complex(v[1], v[2]) * square[1] - (v[0] - v[3]) * square[0]};
                    for (size_t j = 0; j < 2; ++j)
                        require(std::abs(z[j] + m[i] * angle[j]) < 1e-12L * energy * std::sqrt(energy),
                                "massive Weyl equation");
                }
            }
            for (auto x : sum)
                require(std::abs(x) < 1e-12L * energy, "momentum conservation");
        }
    }
}
void check_sparse_adjoint_evaluation() {
    // Six adjoint indices exceed the dense lookup limit. The singlet at
    // position three must not shift the mixed-radix color code.
    Algebra a;
    const std::vector<int> reps{8, 8, 1, 8, 8, 8, 8};
    auto leg = [&](int i) { return a.call("ColorIndex", {a.integer(i)}); };
    auto f = [&](Id x, Id y, Id z) { return a.call("ColorStructure", {x, y, z}); };
    auto tree = [&](int i, int j) {
        auto x = a.atom("x"), y = a.atom("y"), z = a.atom("z");
        return std::vector<Id>{f(leg(1), leg(i), x), f(x, leg(j), y),
                               f(y, leg(5), z), f(z, leg(6), leg(7))};
    };
    const auto left = tree(2, 4), right = tree(4, 2);
    validation_detail::color_network first(a, reps, left), second(a, reps, right);
    const auto combined = a.add({a.mul(left), a.mul({a.integer(2), a.mul(right)})});
    expression_evaluator amplitude(a, combined, {}, reps);
    expression_evaluator plus_scalar(a, a.add({combined, a.integer(1)}), {}, reps);
    auto p = sample_point(std::vector<real>(reps.size(), 0), 492);
    auto high = precision::reconstruct(p);
    std::vector<int> colors(reps.size());
    unsigned left_only = 0, right_only = 0, zero = 0, special = 0;
    for (unsigned t = 0; t < 2048; ++t) {
        p.change_colors(11043 + t);
        high.color_seed = p.color_seed;
        unsigned denominator = 1;
        for (size_t k = 0; k < reps.size(); ++k) {
            if (reps[k] == 1) continue;
            colors[k] = chart_detail::mix(p.color_seed ^ chart_detail::mix(k + 1)) % 8;
            denominator *= validation_detail::color_basis::metric(colors[k]);
        }
        // Recontract every internal sum independently of the support table.
        const auto x = first(colors), y = second(colors);
        const mpq_class raw = x.real() + 2 * y.real();
        const precision::scalar expected(precision::scalar(raw, precision::bits) /
            sqrt(precision::scalar(denominator, precision::bits)), precision::bits);
        const auto direct = precision::narrow_real(expected);
        require(std::abs(amplitude(p) - direct) < 1e-16L, "adjoint color contraction");
        require(std::abs(plus_scalar(p) - (1 + direct)) < 1e-16L, "incomplete adjoint support");
        auto replay = amplitude.precise(p, high);
        require(replay.y == 0 && abs(replay.x - expected) < precision::scalar("1e-38", precision::bits),
                "high-precision adjoint color contraction");
        left_only += x.real() != 0 && y.real() == 0;
        right_only += x.real() == 0 && y.real() != 0;
        zero += x.real() == 0 && y.real() == 0;
        special += raw != 0 && std::find(colors.begin(), colors.end(), 7) != colors.end();
    }
    require(left_only && right_only && zero && special, "adjoint contraction coverage");
}
void check_evaluator() {
    Algebra a;
    auto f = [&](const std::string &text) { return expression_evaluator(a, a.parse(text), {}); };
    auto brackets = f("Times[SpinorChain[Spinor[\"Helicity\",\"Angle\",3],Spinor[\"Helicity\",\"Angle\",4]],"
                      "SpinorChain[Spinor[\"Helicity\",\"Square\",3],Spinor[\"Helicity\",\"Square\",4]]]");
    auto invariant = f("PropDen[Mom[Multiparticle[3,4]],0]");
    auto ref = f("SpinorChain[Spinor[\"Xi\",\"Angle\",3],Spinor[\"Spin\",\"Angle\",1]]");
    auto trace = f("SpinorTrace[Mom[1],Mom[2]]");
    auto dot = f("MomProd[1,2]");
    for (unsigned k = 0; k < 128; ++k) {
        auto p = sample_point({1, 1, 0, 0}, k);
        require(std::abs(brackets(p) + invariant(p)) < 1e-12L * std::abs(invariant(p)), "spinor invariant");
        require(std::abs(trace(p) - 2.L * dot(p)) < 1e-12L * std::abs(dot(p)), "spin trace");
        auto before = ref(p), b = brackets(p);
        p.change_references(k + 1000);
        require(std::abs(ref(p) - before) > 1e-12L && brackets(p) == b, "reference-only change");
    }
    // The two brackets depend on overlapping subsets, and the fourth
    // massive leg is absent. Test a partial spin sum in a permuted order.
    const auto multispin =
        f("Plus[Power[SpinorChain[Spinor[\"Spin\",\"Angle\",1],Spinor[\"Spin\",\"Angle\",2]],2],"
          "Times[SpinorChain[Spinor[\"Spin\",\"Square\",2],Mom[4],Spinor[\"Spin\",\"Angle\",3]],"
          "Power[PropDen[Mom[Multiparticle[1,3]],0],-1]]]");
    const auto bilinear = [](unsigned i, unsigned j) {
        return "SpinorChain[Spinor[\"Spin\",\"Angle\"," + std::to_string(i) + "],Spinor[\"Spin\",\"Angle\"," +
               std::to_string(j) + "]]";
    };
    const auto ab = bilinear(1, 2), cd = bilinear(3, 4), bc = bilinear(2, 3), ad = bilinear(1, 4);
    const auto shared =
        f("Plus[Times[" + ab + "," + bc + "," + cd + "],Times[-1," + ab + "," + bc + "," + ad +
          "],"
          "Times[" +
          ab + "," + ad + "," + cd + "],Times[-1," + bc + "," + ad + "," + cd + "]]");
    for (const auto &amplitude : {multispin, shared}) {
        for (const auto legs : {std::vector<size_t>{}, {2, 0}, {3, 2, 0, 1}}) {
            const auto sum = amplitude.spin_sum(legs);
            for (unsigned k = 0; k < 4; ++k) {
                auto p = sample_point({1, 1, 1, 1}, 83700 + k);
                const auto fast = sum(p);
                real expected = 0;
                for (size_t state = 0; state < (size_t{1} << legs.size()); ++state) {
                    for (size_t j = 0; j < legs.size(); ++j) {
                        const auto t = legs[j], spin = (state >> j) & 1;
                        p.angles[t] = p.angle_basis[t][spin];
                        p.squares[t] = p.square_basis[t][spin];
                    }
                    expected += std::norm(amplitude(p));
                }
                require(std::abs(fast - expected) < 1e-13L * expected, "factorized massive spin sum");
            }
        }
    }
    // The scalar arithmetic loses both components of a small complex summand.
    // Replay must use the same spinor sample, including its imaginary phase.
    std::string chain = "SpinorChain[Spinor[\"Spin\",\"Angle\",1],Spinor[\"Helicity\",\"Angle\",3]]";
    auto target = f(chain);
    mpz_class factor = mpz_class(1) << (std::numeric_limits<real>::digits + 8);
    auto scale = factor.get_str();
    auto cancellation =
        f("Plus[Times[" + scale + "," + chain + "]," + chain + ",Times[-" + scale + "," + chain + "]]");
    auto fixed = sample_point({1, 1, 0, 0}, 17);
    auto expected = target(fixed);
    require(std::abs(cancellation(fixed) - expected) > 0.1L * std::abs(expected),
            "precision control too weak");
    require(std::abs(cancellation.precise(fixed) - expected) < 1e-14L * std::abs(expected),
            "GMP scalar replay");
    auto odd_root = f("Power[Complex[-1,0],Rational[-3,2]]");
    require(std::abs(odd_root.precise(fixed) - complex(0, 1)) < 1e-14L,
            "complex half-integer power in replay");
    // This projection scales as m^2/E. Direct multiplication by the full
    // momentum matrix loses it when the large column cancels.
    auto mass_suppressed = f("SpinorChain[Spinor[\"Spin\",\"Upper\",\"Angle\",1,Rational[-1,2]],"
                             "Mom[1],Spinor[\"Helicity\",\"Square\",3]]");
    auto dirac_rhs = f("Times[Mass[1],SpinorChain[Spinor[\"Spin\",\"Upper\",\"Square\",1,Rational[-1,2]],"
                       "Spinor[\"Helicity\",\"Square\",3]]]");
    for (unsigned k = 0; k < 32; ++k) {
        auto p = sample_point({1e-9L, 1e-9L, 0, 0}, k);
        auto expected = dirac_rhs(p);
        require(std::abs(mass_suppressed(p) - expected) < 1e-12L * std::abs(expected),
                "mass-suppressed Dirac identity");
        auto chart = precision::reconstruct(p);
        auto precise_lhs = mass_suppressed.precise(p, chart), precise_rhs = dirac_rhs.precise(p, chart);
        auto error = (precise_lhs - precise_rhs).magnitude();
        require(error < precise_rhs.magnitude() * precision::scalar("1e-29", precision::bits),
                "precision replay retained machine-precision Weyl contractions");
    }
    std::string i = "ColorIndex[1]", j = "ColorIndex[2]", k = "ColorIndex[3]", l = "ColorIndex[4]";
    auto gen = [](const std::string &i, const std::string &j) {
        return "ColorGenerator[" + i + "," + j + ",dummy]";
    };
    auto delta = [](const std::string &i, const std::string &j) { return "ColorDelta[" + i + "," + j + "]"; };
    expression_evaluator lhs(a, a.parse("Times[" + gen(i, j) + "," + gen(k, l) + "]"), {}, {3, -3, 3, -3});
    expression_evaluator rhs(a,
                             a.parse("Plus[Times[Rational[1,2]," + delta(i, l) + "," + delta(j, k) +
                                     "],Times[Rational[-1,6]," + delta(i, j) + "," + delta(k, l) + "]]"),
                             {}, {3, -3, 3, -3});
    auto p = sample_point({1, 1, 1, 1}, 500);
    auto color_chart = precision::reconstruct(p);
    int active = 0;
    for (unsigned t = 0; t < 500; ++t) {
        p.change_colors(t);
        require(std::abs(lhs(p) - rhs(p)) < 1e-14L, "SU(3) fundamental completeness");
        if (t < 64) {
            color_chart.color_seed = p.color_seed;
            auto error = (lhs.precise(p, color_chart) - rhs.precise(p, color_chart)).magnitude();
            require(error < precision::scalar("1e-38", precision::bits),
                    "precision replay SU(3) completeness");
        }
        if (std::abs(lhs(p)) > 0.01L)
            ++active;
    }
    require(active > 20, "color sample diversity");
    // Two contributions with internal colors 3 and 8 cancel for this external
    // assignment. Rounding their separate matrix entries can leave a false pole test.
    expression_evaluator mixed(a,a.parse("Times[ColorGenerator[ColorIndex[2],ColorIndex[1],u],"
                                         "ColorStructure[u,ColorIndex[3],ColorIndex[4]]]"),{},{3,-3,8,8});
    p.change_colors(11612486440731981006ULL);
    color_chart.color_seed=p.color_seed;
    require(mixed(p)==complex{} && mixed.precise(p,color_chart).magnitude()==0,
            "exact cancellation of adjoint exchange at fixed external colors");

    bool caught = false;
    try {
        f("UnknownVertex[1]");
    } catch (const std::invalid_argument &) {
        caught = true;
    }
    require(caught, "unsupported primitive accepted");
    auto supported_native = f("System`Sin[1]");
    require(std::abs(supported_native(p) - std::sin(1.L)) < 1e-14L,
            "unavailable replay invalidated a native function");
    caught = false;
    try {
        supported_native.precise(p);
    } catch (const std::invalid_argument &) {
        caught = true;
    }
    require(caught, "unsupported high-precision function silently fell back to machine precision");
}
} // namespace
int main() {
    try {
        check_chart();
        check_evaluator();
        check_sparse_adjoint_evaluation();
        std::cout << "physical charts, numerical spinors, and SU(3) passed\n";
    } catch (const std::exception &e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
