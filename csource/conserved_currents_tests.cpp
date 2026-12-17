// External Dirac equations, complementary propagators and the finite
// remainder of a conserved-current contraction. No internal shells required.
#include "conserved_currents.hpp"
#include "hepcat.hpp"
#include "sewing_model.hpp"

#include <iostream>
#include <stdexcept>

namespace {
using namespace hepcat;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

void signed_check(const amp_expression& before, const amp_expression& after) {
    identity_check_options opts;
    opts.seed = 20261217;
    opts.samples = 16;
    auto check = before.check_identity(after, opts);
    require(check.passed() && check.compared == opts.samples, check.detail);
}

void identities() {
    Algebra a;
    const auto zero = a.integer(0), m = a.atom("m");
    std::vector<Id> masses(6, zero);
    a.setKinematics(masses, {});
    auto mom = [&](std::initializer_list<int> labels) {
        std::vector<Id> ids;
        for (int i : labels) ids.push_back(a.integer(i));
        return a.call("Mom", {a.call("Multiparticle", ids)});
    };
    auto spin = [&](int i, bool angle) {
        return a.call("Spinor", {a.atom("\"Helicity\""),
            a.atom(angle ? "\"Angle\"" : "\"Square\""), a.integer(i)});
    };
    auto chain = [&](std::vector<Id> v) { return a.call("SpinorChain", v); };
    auto prop = [&](Id p, Id mass) { return a.pow(a.call("PropDen", {p, mass}), -1); };
    const Id i = spin(1,true), j = spin(2,false), k = spin(5,true), l = spin(6,false);
    const Id K = mom({3,4}), Q = mom({1,3,4}), T = mom({1,5,6});
    const Id angle = chain({i,k}), square = chain({j,l});
    const Id left = chain({i,K,Q,k}), right = chain({j,K,T,l});
    // K = Q-p1 = -T-p2, hence the two regular terms cancel exactly.
    auto pair = a.add({a.mul({square,left,prop(mom({2,5,6}),zero)}),
                       a.mul({angle,right,prop(T,zero)})});
    require(contract_conserved_currents(a,pair) == zero, "missed opposite contact terms");
    auto reversed = a.mul({chain({k,Q,K,i}),prop(Q,zero)});
    require(contract_conserved_currents(a,reversed) == reduceSpinor(a,chain({k,i})),
            "wrong sign at right endpoint");
    for (auto test : {a.mul({left,prop(T,zero)}), a.mul({left,prop(Q,m)}),
                      a.mul({left,a.pow(a.call("PropDen",{Q,zero,m}),-1)}),
                      a.mul({chain({i,mom({3,3,4}),Q,k}),prop(Q,zero)}),
                      a.add({left,prop(Q,zero)})})
        require(contract_conserved_currents(a,test)==test, "cancelled without a matching inverse");
    const auto single = a.call("Mom",{a.integer(3)});
    auto undefined = a.mul({chain({i,single,single,k}),prop(single,zero)});
    require(contract_conserved_currents(a,undefined)==undefined, "cancelled an external zero");
    a.setKinematics(masses, {{{1,3,4},zero}});
    require(contract_conserved_currents(a,pair)==pair, "applied an external rewrite on a cut");
    masses[0] = m;
    a.setKinematics(masses, {});
    auto massive = a.mul({left,prop(Q,zero)});
    require(contract_conserved_currents(a,massive)==massive, "dropped a massive endpoint");

    // With a seventh leg K = Q'-p1-p7 = -T-p2-p7. The two terms
    // containing p7 survive, even though the contact terms still cancel.
    masses.assign(7,zero);
    masses.back() = m;
    a.setKinematics(masses, {});
    const Id Qp = mom({1,3,4,7}), extra = a.call("Mom",{a.integer(7)});
    auto input = a.add({a.mul({square,chain({i,K,Qp,k}),prop(Qp,zero)}),
                        a.mul({angle,right,prop(T,zero)})});
    auto expected = a.mul({a.integer(-1),
        a.add({a.mul({square,chain({i,extra,Qp,k}),prop(Qp,zero)}),
               a.mul({angle,chain({j,extra,T,l}),prop(T,zero)})})});
    auto result = contract_conserved_currents(a,input);
    require(result!=input && result!=zero, "lost the residual momentum");
    std::vector<std::string> labels(7,"0");
    labels.back() = "m";
    signed_check(amp_expression(a,input,labels),amp_expression(a,result,labels));
    signed_check(amp_expression(a,expected,labels),amp_expression(a,result,labels));
    const auto mirror = a.add({a.mul({square,chain({k,Qp,K,i}),prop(Qp,zero)}),
                               a.mul({angle,chain({l,T,K,j}),prop(T,zero)})});
    auto opposite = contract_conserved_currents(a,mirror);
    require(opposite!=mirror && opposite!=zero, "lost a right-end residual momentum");
    signed_check(amp_expression(a,mirror,labels),amp_expression(a,opposite,labels));
}

void sewn_examples(const std::string& models) {
    const auto sewing = model(models,2,"SM",4).matched_sewing_inputs();
    auto test = [&](std::vector<std::string> legs, std::size_t bound) {
        std::size_t count = 0;
        const auto original = generation::sew_matched_trees(sewing->blocks,legs,count);
        auto reduced = original;
        reduced.reduce();
        std::cout << legs.size() << " legs, " << count << " trees, score "
                  << original.complexity() << " -> " << reduced.complexity() << '\n';
        require(count && reduced.complexity() && reduced.complexity()<=bound &&
                reduced.leaf_count()<original.leaf_count(),"missed current cancellation");
        signed_check(original,reduced);
    };
    test({"ne","Ne","nm","Nm","nl","Nl","h"},24);
    test({"ne","Ne","ne","Ne","nm","Nm","h","h"},1224);
}
} // namespace

int main(int argc, char** argv) try {
    identities();
    if (argc!=2) throw std::runtime_error("expected model directory");
    sewn_examples(argv[1]);
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
