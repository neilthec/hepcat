// Independent reference values from MG5_aMC 3.8.1, massive one-flavor
// QED, on-shell scheme, alpha^-1=137.035999084 and m=mu=1. Fixed-helicity
// weights were summed and divided by four, with no symmetry factors.
// The test executable does not depend on the external generator.
#include "qed_nlo_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace hepcat::qed_nlo;

void close(double x,double ref,const std::string& label) {
    if (!std::isfinite(x) || std::abs(x-ref)>1e-8*std::abs(ref)) {
        std::cerr<<label<<" got "<<x<<", expected "<<ref<<'\n';
        throw std::runtime_error("Incorrect NLO matrix element");
    }
}

std::string conjugate(std::string s) {
    for (char& c:s) c=c=='e'?'E':c=='E'?'e':c;
    return s;
}

template<class Action>
void expect_invalid(Action action) {
    try {
        action();
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("Invalid QED event accepted");
}

void test_virtual(matrix& m,std::string legs,event p,weight ref) {
    auto test=[&](const std::string& labels) {
        auto x=m.evaluate(labels,p);
        close(x.born,ref.born,labels+" Born");
        close(x.finite,ref.finite,labels+" finite");
        close(x.pole,ref.pole,labels+" pole");
        close(m.born(labels,p),ref.born,labels+" fast Born");
    };
    test(legs);
    test(conjugate(legs));
    std::swap(p[2],p[3]);
    std::swap(legs[2],legs[3]);
    test(legs);
}

void test_real(matrix& m,std::string legs,event p,double ref) {
    close(m.real(legs,p),ref,legs+" real");
    close(m.real(conjugate(legs),p),ref,legs+" conjugate");
    std::swap(p[1],p[0]);
    std::swap(legs[1],legs[0]);
    std::swap(p[4],p[2]);
    std::swap(legs[4],legs[2]);
    close(m.real(legs,p),ref,legs+" permutation");
}
} // namespace

int main(int argc,char** argv) {
    if (argc!=2) return 2;
    matrix m(argv[1]);

    const event ee={{{1.25,0,0,.75},{1.25,0,0,-.75},
                     {1.25,.72,0,.21},{1.25,-.72,0,-.21}}};
    test_virtual(m,"eeee",ee,{.8777568634785713,-.009237380028671551,.0002799422161083347});
    test_virtual(m,"eEeE",ee,{.5325011678528987,.0031184634403722935,.0010251677962076463});
    const weight pair={.05071663366975688,.0008550965100895847,.00006728272834002278};
    test_virtual(m,"eEaa",{{ee[0],ee[1],{1.25,1.2,0,.35},{1.25,-1.2,0,-.35}}},pair);
    test_virtual(m,"aaeE",{{{1.25,0,0,1.25},{1.25,0,0,-1.25},ee[2],ee[3]}},pair);
    test_virtual(m,"eaea",{{ee[0],{.75,0,0,-.75},ee[2],{.75,-.72,0,-.21}}},
                 {.028044601933757077,.00010889391777305709,.00001573388144873983});
    test_virtual(m,"aaaa",{{{.5,0,0,.5},{.5,0,0,-.5},{.5,.48,0,.14},{.5,-.48,0,-.14}}},
                 {0,1.3047874290779948e-10,0});

    // Real-emission channels and the crossed process above pair threshold.
    test_real(m,"eEaaa",{{
        {1.25,0,0,0.75},
        {1.25,0,0,-0.75},
        {0.71432356201161,-0.5270334513014863,0.41271530295225345,0.24931901484489305},
        {0.6182145315646514,-0.5412705532082511,0.05606225323125733,-0.2933810134108367},
        {1.167461906423739,1.0683040045097374,-0.46877755618351075,0.04406199856594368}}},
        0.031665198097652586);
    test_real(m,"eaeaa",{{
        {1.25,0,0,0.75},
        {0.75,0,0,-0.75},
        {1.0741714744400561,-0.26568487044939776,0.26621939217560786,-0.11127956391297145},
        {0.39886795511885204,0.2974876528012177,0.25771114881403406,0.06466611035517349},
        {0.526960570441092,-0.03180278235181992,-0.523930540989642,0.04661345355779797}}},
        0.013071813181728396);
    test_real(m,"aaeEa",{{
        {1.5508407232930828,0,0,1.5508407232930828},
        {1.5508407232930828,0,0,-1.5508407232930828},
        {1.1941105476462386,0.43,0.41,0.27},
        {1.2076423311560422,-0.5,-0.22,0.4},
        {0.6999285677838847,0.07,-0.18999999999999997,-0.67}}},
        0.02233694218883826);
    test_real(m,"eeeea",{{
        {1.25,0,0,0.75},
        {1.25,0,0,-0.75},
        {1.0537821514209431,0.039939058057351616,0.14818374099053216,-0.2947936111941602},
        {1.0348880753226921,0.23584544242183433,0.0812908312145677,0.09360585715861984},
        {0.41132977325636516,-0.27578450047918596,-0.22947457220509987,0.20118775403554037}}},
        0.295392266956903);
    test_real(m,"eEeEa",{{
        {1.25,0,0,0.75},
        {1.25,0,0,-0.75},
        {1.112915208581676,-0.18935323338703314,0.2404684963669922,-0.38065800497726204},
        {1.0547269472050365,0.2549702628244527,-0.21042160042212119,0.05623031487977546},
        {0.3323578442132875,-0.06561702943741951,-0.030046895944870984,0.3244276900974866}}},
        0.17055867528420154);
    test_real(m,"eaeeE",{{
        {1.9492150136266537,0,0,1.6731524644656732},
        {1.6731524644656735,0,0,-1.6731524644656732},
        {1.1941105476462386,0.43,0.41,0.27},
        {1.2076423311560422,-0.5,-0.22,0.4},
        {1.2206145992900461,0.07,-0.18999999999999997,-0.67}}},
        0.04058748544592591);
    // Check the rest-spin sum after a non-collinear boost. Individual
    // spin coefficients can change, while the sum must remain invariant.
    event boosted = ee;
    for (int i=0;i<4;i++) {
        boosted[i][0] = 1.25*ee[i][0] + .75*ee[i][2];
        boosted[i][2] =  .75*ee[i][0] + 1.25*ee[i][2];
    }
    test_virtual(m,"eEeE",boosted,{.5325011678528987,.0031184634403722935,.0010251677962076463});

    expect_invalid([&] { m.born("eeaa",ee); });    // Wrong charge
    expect_invalid([&] { m.evaluate("eEaa",ee); }); // Off shell
    expect_invalid([&] { m.real("eeeee",ee); });
    auto unbalanced=ee;
    unbalanced[3]=unbalanced[2];
    expect_invalid([&] { m.born("eeee",unbalanced); });
    std::cout<<"QED NLO matrix elements passed\n";
}
