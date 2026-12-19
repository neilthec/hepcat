#include "generation_feynman.hpp"
#include "validation_feynman.hpp"
#include "validation_dirac_current.hpp"

#include <filesystem>
#include <iostream>
#include <stdexcept>

using namespace hepcat;

namespace {

void require(bool condition, const std::string& message) {
    if (!condition)
        throw std::runtime_error(message);
}

template <class F> void rejects(F operation, const char* why) {
    try {
        operation();
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error(why);
}

void contraction_tests() {
    Algebra a;
    const auto convert = [&](const std::string& expr) { return feynman_to_spinors(a, a.parse(expr)); };
    const auto angle = a.parse("SpinorChain[Spinor[\"Spin\",\"Angle\",1],Spinor[\"Spin\",\"Angle\",2]]");
    const auto square = a.parse("SpinorChain[Spinor[\"Spin\",\"Square\",1],Spinor[\"Spin\",\"Square\",2]]");
    require(convert("DiracChain[FermionBar[1,m,\"Dirac\"],DiracWord[],FermionKet[2,m,\"Dirac\"]]") ==
                a.add({a.mul({a.integer(-1), angle}), a.mul({a.integer(-1), square})}),
            "all-incoming Yukawa bilinear");
    require(
        convert("DiracChain[FermionBar[1,m,\"Dirac\"],DiracWord[DiracGamma5],FermionKet[2,m,\"Dirac\"]]") ==
            a.add({angle, a.mul({a.integer(-1), square})}),
        "gamma5 must act with opposite chiral signs");
    require(convert("Times[LorentzMetric[i,j],LorentzMetric[j,i]]") == a.integer(4), "trace of metric");
    require(convert("Times[LorentzMomentum[Mom[1],i],LorentzMetric[i,j],LorentzMomentum[Mom[2],j]]") ==
                a.parse("MomProd[1,2]"),
            "momentum contraction");
    require(convert("DiracChain[FermionBar[1,0,\"L\"],DiracWord[],FermionKet[2,0,\"L\"]]") == a.integer(0),
            "forbidden massless chiral bilinear");
    // Seventeen independent contractions have 2^17 expanded choices. Each
    // momentum sum is a single vector until it meets its own partner.
    std::vector<Id> factors;
    for (int i = 0; i < 17; ++i) {
        const auto index = a.atom("mu" + std::to_string(i));
        auto p = [&](int leg) { return a.call("LorentzMomentum", {a.call("Mom", {a.integer(leg)}), index}); };
        factors.push_back(a.add({p(1), p(2)}));
        factors.push_back(p(3));
    }
    const auto dot = a.add({a.parse("MomProd[1,3]"), a.parse("MomProd[2,3]")});
    require(feynman_to_spinors(a, a.mul(factors)) == a.pow(dot, 17), "independent momentum sums");
    const std::string current =
        "DiracChain[FermionBar[1,m,\"Dirac\"],DiracWord[DiracGamma[i]],FermionKet[2,m,\"Dirac\"]]";
    require(convert("Times[" + current + ",Plus[LorentzMomentum[Mom[3],i],LorentzMomentum[Mom[4],i]]]") ==
                convert("Times[" + current + ",LorentzMomentum[Mom[Multiparticle[3,4]],i]]"),
            "the summed momentum of a fermion current");
    rejects([&] { convert("Times[" + current + ",Plus[LorentzMomentum[Mom[3],i],LorentzMomentum[Mom[4],j]]]"); },
            "merged momenta with different Lorentz indices");
    // Nine currents with gamma (1 - gamma5) would produce 4^9 terms.
    // Each current must reduce to twice its left-handed component first.
    std::vector<Id> projected;
    const auto bar = a.parse("FermionBar[1,m,\"Dirac\"]"), ket = a.parse("FermionKet[2,m,\"Dirac\"]");
    for (int i = 0; i < 9; ++i) {
        auto mu = a.atom("mu" + std::to_string(i)), gamma = a.call("DiracGamma", {mu});
        auto vector = a.call("DiracChain", {bar, a.call("DiracWord", {gamma}), ket});
        auto axial = a.call("DiracChain", {bar, a.call("DiracWord", {gamma, a.atom("DiracGamma5")}), ket});
        projected.push_back(a.add({vector, a.mul({a.integer(-1), axial})}));
        projected.push_back(a.call("LorentzMomentum", {a.parse("Mom[3]"), mu}));
    }
    const auto left_chain = a.parse("SpinorChain[Spinor[\"Spin\",\"Square\",1],Mom[3],Spinor[\"Spin\",\"Angle\",2]]");
    require(feynman_to_spinors(a, a.mul(projected)) == a.pow(a.mul({a.integer(2), left_chain}), 9),
            "project chiral currents before multiplying them");
    // Internal color indices must stay exposed even when couplings combine.
    auto v = a.parse("DiracChain[FermionBar[1,m,\"L\"],DiracWord[DiracGamma[i]],FermionKet[2,m,\"L\"]]");
    auto ax = a.parse("DiracChain[FermionBar[1,m,\"L\"],DiracWord[DiracGamma[i],DiracGamma5],FermionKet[2,m,\"L\"]]");
    auto color = a.parse("ColorDelta[ColorIndex[1],k]"), partner = a.parse("ColorDelta[k,ColorIndex[2]]");
    auto colored = a.add({a.mul({a.atom("gv"), color, v}), a.mul({a.atom("ga"), color, ax})});
    auto contracted = a.mul({partner, colored, a.parse("LorentzMomentum[Mom[3],i]")});
    require(feynman_to_spinors(a, contracted) ==
                a.mul({color, partner, a.parse("Plus[gv,Times[-1,ga]]"), left_chain}),
            "keep open color factors outside the collected coupling");
    // Seventeen independent symmetric polarizations would multiply out to
    // 2^17 choices merely because the diagram also has a fermion chain.
    const std::string left =
        "DiracChain[FermionBar[1,0,\"L\"],DiracWord[DiracGamma[i]],FermionKet[2,0,\"L\"]]";
    std::vector<Id> mixed{a.parse(left), a.parse("LorentzMetric[i,j]"),
                          a.parse("PolarizationVector[3,j,0,1]")};
    auto attached = convert("Times[" + left + ",PolarizationVector[3,i,0,1]]");
    require(feynman_to_spinors(a, a.mul(mixed)) == attached,
            "metric on a polarization meeting a fermion current");
    std::vector<Id> expected{attached};
    for (int leg = 4; leg <= 20; ++leg) {
        const auto index = a.atom("mu" + std::to_string(leg));
        auto e = a.call("PolarizationVector", {a.integer(leg), index, a.atom("m"), a.atom("Automatic")});
        auto p = a.call("LorentzMomentum", {a.call("Mom", {a.integer(2)}), index});
        mixed.insert(mixed.end(), {e, p});
        expected.push_back(feynman_to_spinors(a, a.mul({e, p})));
    }
    require(feynman_to_spinors(a, a.mul(mixed)) == a.mul(expected),
            "independent vectors in a diagram with a fermion current");
    // A chain of 17 two-term vector projectors has 2^17 distributed
    // terms. Each acts on the same vector, with eigenvalue 1 - p.p.
    std::vector<Id> path;
    auto index = [&](int j) { return a.atom("line" + std::to_string(j)); };
    auto field = [&](int j) { return a.call("LorentzMomentum", {a.parse("Mom[1]"), index(j)}); };
    path.push_back(field(0));
    for (int j = 0; j < 17; ++j)
        path.push_back(a.add({a.call("LorentzMetric", {index(j + j%2), index(j + 1 - j%2)}),
                              a.mul({a.integer(-1), field(j), field(j + 1)})}));
    path.push_back(field(17));
    auto pp = a.parse("MomProd[1,1]");
    auto expected_path = a.mul({pp, a.pow(a.add({a.integer(1), a.mul({a.integer(-1), pp})}), 17)});
    require(feynman_to_spinors(a, a.mul(path)) == expected_path, "factored vector tree");
    // Replace the endpoint by a fermion line. The same 17 projectors
    // must act on p before multiplying out the two chiral components.
    auto gamma = a.call("DiracGamma", {index(17)});
    auto line = a.call("DiracChain", {bar, a.call("DiracWord", {gamma}), ket});
    auto weight = a.pow(a.add({a.integer(1), a.mul({a.integer(-1), pp})}), 17);
    auto mixed_path = path;
    mixed_path.back() = line;
    require(feynman_to_spinors(a, a.mul(mixed_path)) ==
                feynman_to_spinors(a, a.mul({weight, field(17), line})),
            "contract vector branches before expanding a fermion current");
    auto axial = a.call("DiracChain", {bar, a.call("DiracWord", {gamma, a.atom("DiracGamma5")}), ket});
    auto chiral = a.add({a.mul({color, line}), a.mul({a.integer(-1), color, axial})});
    mixed_path.back() = chiral;
    mixed_path.push_back(partner);
    require(feynman_to_spinors(a, a.mul(mixed_path)) ==
                feynman_to_spinors(a, a.mul({weight, field(17), chiral, partner})),
            "preserve open color indices and chiral signs across a vector branch");
    // End the same path at a branching vertex. Compare against directly
    // distributing that one vertex, including both massive spin indices.
    auto metric = [&](int i, int j) { return a.call("LorentzMetric", {index(i), index(j)}); };
    auto e1 = a.call("PolarizationVector", {a.integer(2), index(18), a.atom("m"), a.atom("Automatic")});
    auto e2 = a.call("PolarizationVector", {a.integer(3), index(19), a.atom("m"), a.atom("Automatic")});
    auto vertex = a.add({a.mul({metric(17, 18), field(19)}),
                         a.mul({metric(17, 19), field(18)}), a.mul({metric(18, 19), field(17)})});
    auto direct = feynman_to_spinors(a, a.mul({e1, e2, vertex, field(17)}));
    path.pop_back();
    path.insert(path.end(), {vertex, e1, e2});
    require(feynman_to_spinors(a, a.mul(path)) ==
                a.mul({direct, a.pow(a.add({a.integer(1), a.mul({a.integer(-1), pp})}), 17)}),
            "preserve polarization contractions at a branching vertex");
    // The bound still applies when two momentum sums must be distributed
    // to form scalar products, even though they each have only one index.
    std::vector<Id> large_sum;
    for (int i = 1; i <= 317; ++i)
        large_sum.push_back(a.call("LorentzMomentum", {a.call("Mom", {a.integer(i)}), a.atom("mu")}));
    try {
        feynman_to_spinors(a, a.pow(a.add(std::move(large_sum)), 2));
        throw std::runtime_error("accepted an unbounded scalar product expansion");
    } catch (const std::length_error& error) {
        require(std::string(error.what()).find("100000") != std::string::npos, "missing dot product limit");
    }
    // This valid matrix contraction has 2^1000 chiral expansions. Reject it
    // before instantiating any intermediate powers.
    try {
        convert("Power[DiracChain[FermionBar[1,m,\"Dirac\"],DiracWord[],FermionKet[2,m,\"Dirac\"]],1000]");
        throw std::runtime_error("accepted an unbounded Lorentz expansion");
    } catch (const std::length_error& error) {
        require(std::string(error.what()).find("100000") != std::string::npos,
                "missing expansion limit detail");
    }
    rejects([&] { convert("Times[PolarizationVector[1,i,0,Automatic],LorentzMomentum[Mom[2],i]]"); },
            "factored vector contraction accepted an unspecified massless helicity");
    rejects([&] { convert("LorentzMomentum[Mom[1],freeIndex]"); }, "accepted an open Lorentz index");
    rejects([&] { convert("PolarizationVector[3,mu,0,Automatic]"); }, "accepted ambiguous photon helicity");
    rejects(
        [&] { convert("DiracChain[FermionBar[1,m,\"Dirac\"],DiracWord[Other],FermionKet[2,m,\"Dirac\"]]"); },
        "accepted an unknown Dirac operator");
}

void process_test(const model& m, const std::vector<std::string>& process, size_t expected,
                  bool emit_oracle) {
    Algebra a(&m.algebra());
    std::vector<std::string> particles;
    std::vector<Id> masses;
    for (const auto& state : process) {
        particles.push_back(generation::feynman_external(m, state));
        masses.push_back(a.parse(m.particle(particles.back()).mass));
    }
    a.setKinematics(masses, {});
    const auto plans = generation::diagram_plans(m, particles);
    require(plans.size() == expected, "unexpected Feynman diagram count");
    size_t index = 0;
    for (const auto& plan : plans) {
        auto raw = generation::sew_feynman(a, m, process, plan);
        auto result = a.format(feynman_to_spinors(a, raw));
        require(!result.empty() && result.find("Dirac") == result.npos &&
                    result.find("PolarizationVector") == result.npos && result.find("Lorentz") == result.npos,
                "raw tensors remain in contracted Feynman diagram");
        if (emit_oracle) {
            // Tab-separated records keep FullForm source intact even for the large vector trees.
            std::string label;
            for (const auto& name : process)
                label += name;
            std::cout << label << '\t' << ++index << '\t' << a.format(raw) << '\t' << result << '\n';
        }
    }
}

void current_test(const model& rules, std::vector<int> types) {
    using namespace validation;
    std::vector<std::string> names;
    std::vector<Id> masses, terms;
    std::vector<real> numeric;
    Algebra a(&rules.algebra());
    for (int t : types) {
        names.push_back(t == 1 ? "e" : t == -1 ? "E" : t == 2 ? "A.+" : "A.-");
        masses.push_back(a.parse(rules.particle(generation::feynman_external(rules,names.back())).mass));
        numeric.push_back(std::abs(t) == 1 ? 1 : 0);
    }
    a.setKinematics(masses,{});
    for (const auto& tree : generation::diagram_plans(rules,names))
        terms.push_back(feynman_to_spinors(a,generation::sew_feynman(a,rules,names,tree)));
    const real e = 1.L/3;
    expression_evaluator direct(a,a.add(terms),model_parameters(rules,{{"Me",1},{"EE",e}}));
    const dirac_current::recursion replay(types);
    for (unsigned i = 0;i<4;++i) {
        auto p=sample_point(numeric,651123+i);
        const auto expected=direct(p);
        for (auto gauge:{dirac_current::gauge::independent,dirac_current::gauge::physical,
                         dirac_current::gauge::spurious}) {
            const auto value=replay(p,e,gauge);
            require(std::abs(value-expected)<=1e-9L*std::abs(expected),
                    "Signed subset currents disagree with explicit Feynman tensors");
        }
    }
}

} // namespace

int main(int argc, char** argv) {
    try {
        contraction_tests();
        const auto directory = argc > 1 ? std::filesystem::path(argv[1])
                                        : std::filesystem::path("tests/reference-models/calchep");
        const bool emit_oracle = argc == 3 && std::string(argv[2]) == "--emit-oracle";
        if (argc > 2 && !emit_oracle)
            throw std::invalid_argument("usage: test_validation_feynman [model-directory [--emit-oracle]]");
        model sm(directory, 1), qed(directory, 2);
        process_test(qed, {"e", "E", "A.+", "A.-"}, 2, emit_oracle);
        process_test(qed, {"e", "E", "A.+", "A.+", "A.-"}, 6, emit_oracle);
        process_test(qed, {"e", "E", "E", "e"}, 2, emit_oracle);
        process_test(sm, {"Z", "Z", "W+", "W-"}, 4, emit_oracle);
        process_test(sm, {"W+", "W-", "W+", "W-"}, 7, emit_oracle);
        process_test(sm, {"G.+", "G.+", "G.-", "G.-"}, 6, emit_oracle);
        process_test(sm, {"ne", "Ne", "e", "E"}, 2, emit_oracle);
        process_test(sm, {"h", "h", "h", "h"}, 4, emit_oracle);
        process_test(sm, {"W+", "W-", "h", "h"}, 4, emit_oracle);
        process_test(sm, {"u", "U", "C", "c"}, 4, emit_oracle);
        if (!emit_oracle) {
            current_test(qed, {2,-1,1,-2,2});
            current_test(qed, {-1,1,-1,1,2});
            current_test(qed, {1,-1,1,-1,1,-1});
        }
        if (!emit_oracle)
            std::cout << "Native Feynman tensor and spinor contractions passed.\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
