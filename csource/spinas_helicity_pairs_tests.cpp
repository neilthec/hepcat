#include "sewing_blocks.hpp"
#include "spinas_helicity_pairs.hpp"
#include <iostream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::spinas_detail;

namespace {
void check_structural_proof() {
    Algebra a;
    const std::vector<int> identity{0,1,2,3};
    const std::vector<std::vector<int>> spins{{0,0,-2,2},{0,0,2,-2}};
    const std::vector<int> ranks{1,1,0,0};
    auto pair = [&](std::vector<Id> left, std::vector<Id> right, bool expected) {
        const auto proof = conjugate_partners(a,spins,{{left,identity},{right,identity}},ranks);
        if ((proof[0]==1 && proof[1]==0) != expected)
            throw std::runtime_error("Unexpected polarization conjugation certificate");
    };
    // Reversing an even-insertion chain contributes a sign. One overall
    // sign is immaterial, but a different sign on just one coefficient
    // would change the interference of two color components.
    const auto x = a.parse(R"(SpinorChain[Spinor["Spin","Angle",1],Spinor["Helicity","Angle",3]])");
    const auto y = a.parse(R"(SpinorChain[Spinor["Spin","Square",2],Spinor["Helicity","Square",4]])");
    const auto u = a.parse(R"(SpinorChain[Spinor["Helicity","Square",3],Spinor["Spin","Square",1]])");
    const auto v = a.parse(R"(SpinorChain[Spinor["Helicity","Angle",4],Spinor["Spin","Angle",2]])");
    const Id lhs=a.mul({x,y}), rhs=a.mul({u,v});
    const auto t=a.parse("SpinorTrace[Mom[1],Mom[2],Mom[3],Mom[4]]");
    const auto tc=a.parse("SpinorTrace[Mom[2],Mom[3],Mom[4],Mom[1]]");
    pair({lhs},{rhs},true);
    const auto zero = a.parse(R"(SpinorChain[Spinor["Helicity","Angle",3],Mom[1],Mom[1],Spinor["Helicity","Angle",3]])");
    pair({a.add({lhs,a.mul({zero,lhs})})},{rhs},true);
    pair({lhs,a.mul({t,lhs})},{rhs,a.mul({tc,rhs})},true);
    pair({lhs,a.mul({t,lhs})},{rhs,a.mul({t,rhs})},false);
    pair({lhs,lhs},{rhs,a.mul({a.integer(-1),rhs})},false);
    pair({lhs},{a.mul({a.integer(2),rhs})},false);
    pair({lhs},{},false);
    const auto c = a.parse(R"(ModelParameter["z","m","Complex"])");
    pair({a.mul({c,lhs})},{a.mul({c,rhs})},false);
    const auto q = a.parse(R"(ModelParameter["x","m","Real"])");
    pair({a.mul({q,lhs})},{a.mul({q,rhs})},true);
    // Opposite helicities can factor the same terms differently. Check
    // common signs as well as a near miss which would corrupt interference.
    const auto z = a.parse(R"(ModelParameter["x","z","Real"])");
    const auto factored = a.mul({a.add({q,z}), lhs});
    const auto expanded = a.add({a.mul({q,rhs}), a.mul({z,rhs})});
    pair({factored,lhs}, {expanded,rhs}, true);
    pair({factored,lhs}, {a.mul({a.integer(-1),expanded}),rhs}, false);
    pair({factored}, {a.add({expanded,rhs})}, false);
    std::size_t limit=1;
    if (helicity_proof::paired(a,{{factored},identity},{{expanded},identity},ranks,{0,1},limit))
        throw std::runtime_error("Unfinished distributive proof accepted");

    // Remapping the legs is part of the certificate. A common coefficient
    // must not hide an inequivalent change in a momentum insertion.
    const auto p13=a.parse("PropDen[Mom[Multiparticle[1,3]],0]");
    const auto p14=a.parse("PropDen[Mom[Multiparticle[1,4]],0]");
    pair({a.mul({p13,lhs})},{a.mul({p14,rhs})},false);
    const auto ru=a.parse(R"(SpinorChain[Spinor["Helicity","Square",4],Spinor["Spin","Square",1]])");
    const auto rv=a.parse(R"(SpinorChain[Spinor["Helicity","Angle",3],Spinor["Spin","Angle",2]])");
    const auto swapped=conjugate_partners(a,spins,{{{a.mul({p13,lhs})},identity},
                                                   {{a.mul({p14,ru,rv})},{0,1,3,2}}},ranks);
    if (swapped[0]!=1) throw std::runtime_error("Missed conjugation with permuted massless legs");
}

void check_sewn_family(const char* directory) {
    const generation::matched_vertices blocks{model(directory,3,"QED"),0,{},{}};
    for (int count : {2,3,4}) {
        Algebra tree;
        std::vector<int> permutation(count+2), ranks(count+2);
        std::iota(permutation.begin(),permutation.end(),0);
        ranks[0]=ranks[1]=1;
        std::vector<std::vector<int>> spins;
        std::vector<helicity_terms> terms;
        for (int bits=0; bits<(1<<count); ++bits) {
            std::vector<std::string> labels{"e","E"};
            spins.emplace_back(count+2);
            for (int j=0; j<count; ++j) {
                const bool plus = bits & (1<<j);
                labels.emplace_back(plus ? "A.+" : "A.-");
                spins.back()[j+2]=plus ? 2 : -2;
            }
            std::size_t trees=0;
            const auto amp = generation::sew_matched_trees(blocks,labels,trees);
            terms.push_back({{validation_detail::import_expression(tree,amp)},permutation});
        }
        const auto partners=conjugate_partners(tree,spins,terms,ranks);
        for (std::size_t i=0; i<partners.size(); ++i)
            if (partners[i]!=partners.size()-1-i)
                throw std::runtime_error("Missed a sewn QED conjugate pair for "+std::to_string(count)+" photons");
    }
}
} // namespace

int main(int argc, char** argv) try {
    if (argc!=2) throw std::invalid_argument("Expected the HEPCAT models directory");
    check_structural_proof();
    check_sewn_family(argv[1]);
    std::cout<<"SPINAS helicity certificates passed\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
