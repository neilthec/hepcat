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

void higher_virtual(matrix& m,const std::string& legs,const event& p,weight ref) {
    auto x=m.evaluate(legs,p);
    close(x.born,ref.born,legs+" Born");
    close(x.finite,ref.finite,legs+" finite");
    close(x.pole,ref.pole,legs+" pole");
    close(m.born(legs,p),ref.born,legs+" fast Born");
    close(m.real(legs,p),ref.born,legs+" fast tree");
    if(legs=="eEaaa") {
        // A full deterministic enumeration checks the normalization of
        // stochastic spin sampling and the correlation with the Born term.
        weight sum{};
        for(unsigned h=0;h<32;h++) {
            auto w=m.sample(legs,p,h);
            close(m.sample_tree(legs,p,h),w.born,legs+" sampled Born");
            sum.born+=w.born/32;
            sum.finite+=w.finite/32;
            sum.pole+=w.pole/32;
        }
        close(sum.born,x.born,legs+" sampled Born sum");
        close(sum.finite,x.finite,legs+" sampled finite sum");
        close(sum.pole,x.pole,legs+" sampled pole sum");
    }
}

// The real-emission references were obtained by summing the independent
// uncompressed rooted-current recursion in every external spin state.
void seven_tree(matrix& m,const std::string& legs,double ref) {
    event p{{{},{},{0,.43,.41,.27},{0,-.5,-.22,.4},{0,-.36,.33,-.56},
             {0,.6,-.27,.45},{0,-.17,-.25,-.56}}};
    double E=0;
    for(int i=2;i<7;i++) {
        auto& v=p[i];
        v[0]=std::sqrt((legs[i]!='a')+v[1]*v[1]+v[2]*v[2]+v[3]*v[3]);
        E+=v[0];
    }
    p[0][0]=(E*E+(legs[0]!='a')-(legs[1]!='a'))/(2*E);
    p[1][0]=E-p[0][0];
    p[0][3]=std::sqrt(p[0][0]*p[0][0]-(legs[0]!='a'));
    p[1][3]=-p[0][3];
    double sum=0;
    for(unsigned h=0;h<128;h++) sum+=m.sample_tree(legs,p,h)/128;
    close(sum,ref,legs+" sampled emission");
    close(m.real(legs,p),ref,legs+" emission");
    close(m.real(conjugate(legs),p),ref,legs+" conjugate");
    expect_invalid([&]{m.evaluate(legs,p);});
    expect_invalid([&]{m.born(legs,p);});
}

void test_higher(matrix& m) {
    higher_virtual(m,"eEaaa",{{
        {1.25,0,0,0.75},
        {1.25,0,0,-0.75},
        {0.71432356201161,-0.5270334513014863,0.41271530295225345,0.24931901484489305},
        {0.6182145315646514,-0.5412705532082511,0.05606225323125733,-0.2933810134108367},
        {1.167461906423739,1.0683040045097374,-0.46877755618351075,0.04406199856594368}}},
        {0.0316651980976526,0.0006508458794611578,4.200832680083469e-05});
    higher_virtual(m,"eeeea",{{
        {1.25,0,0,0.75},
        {1.25,0,0,-0.75},
        {1.0537821514209431,0.039939058057351616,0.14818374099053216,-0.2947936111941602},
        {1.0348880753226921,0.23584544242183433,0.0812908312145677,0.09360585715861984},
        {0.41132977325636516,-0.27578450047918596,-0.22947457220509987,0.20118775403554037}}},
        {0.2953922669569028,-0.011245159462753401,6.735486784581326e-05});
    higher_virtual(m,"eEaaaa",{{
        {1.3781817420443523,0,0,0.94835906391219027},
        {1.3781817420443523,0,0,-0.94835906391219027},
        {0.6526101439603893,0.42999999999999999,0.40999999999999998,0.27000000000000002},
        {0.6770524351924303,-0.5,-0.22,0.40000000000000002},
        {0.743034319530397,-0.35999999999999999,0.33000000000000002,-0.56000000000000005},
        {0.68366658540548841,0.42999999999999999,-0.52000000000000002,-0.10999999999999999}}},
        {0.012435938417612875,0.0002492999356316133,2.3343695583025535e-05});
    higher_virtual(m,"eEeEaa",{{
        {1.9142268918690832,0,0,1.632257514473366},
        {1.9142268918690832,0,0,-1.632257514473366},
        {1.1941105476462386,0.43,0.41,0.27},
        {1.2076423311560422,-0.5,-0.22,0.4},
        {0.743034319530397,-0.36,0.33,-0.56},
        {0.6836665854054884,0.43,-0.52,-0.10999999999999999}}},
        {0.08033117225666525,0.0017647972114181044,0.0003887667685119449});
    higher_virtual(m,"eeeeeE",{{
        {2.429474401133509,0,0,2.214124175777642},
        {2.429474401133509,0,0,-2.214124175777642},
        {1.1941105476462386,0.43,0.41,0.27},
        {1.2076423311560422,-0.5,-0.22,0.4},
        {1.2458330546265017,-0.36,0.33,-0.56},
        {1.2113628688382354,0.43,-0.52,-0.10999999999999999}}},
        {0.001771416890922084,1.3678178074041732e-05,4.494502059507286e-06});
    // Loop-induced six-photon cross-check against quadruple-precision
    // MadLoop, with vanishing tree and infrared pole.
    higher_virtual(m,"aaaaaa",{{
        {0.5,0,0,0.5},
        {0.5,0,0,-0.5},
        {0.24834022545079817,-0.08362239977230516,-0.1973488634626402,-0.12543359965845774},
        {0.22966188382799535,0.21407334341710121,-0.08027750378141295,-0.02174182394079934},
        {0.2899129627262754,0.06689791981784413,0.2809712632349453,0.025086719931691547},
        {0.23208492799493102,-0.1973488634626402,-0.0033448959908922065,0.12208870366756554}}},
        {0,2.23491698144e-14,0});
    seven_tree(m,"eEaaaaa",.03167901769810326);
    seven_tree(m,"eEeEaaa",.2578322683169277);
    seven_tree(m,"eEeEeEa",.002818521832638363);
    seven_tree(m,"aaeeEEa",4.213063225648716e-5);
    seven_tree(m,"aeaeeEa",.01183725290399284);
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
    test_higher(m);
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
