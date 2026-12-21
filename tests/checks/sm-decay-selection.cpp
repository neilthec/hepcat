// Model 1. The selection rules act on physical outgoing helicities only.
#include "sm_decay_selection.hpp"
#include "model.hpp"
#include "validation_color.hpp"
#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hepcat::sm_loop;
using std::string;
void check(bool yes, const string& message) {
    if (!yes) throw std::logic_error(message);
}

// Independent two-component check in the parent's rest frame. Strip the
// nonzero energy and normalizations. p and q are complementary projectors.
struct dyad { int a,b,c,d; };
dyad operator*(dyad x, dyad y) {
    return {x.a*y.a+x.b*y.c, x.a*y.b+x.b*y.d,
            x.c*y.a+x.d*y.c, x.c*y.b+x.d*y.d};
}
int tr(dyad x) { return x.a+x.d; }
void spinor_check() {
    const dyad p{1,0,0,0}, q{0,0,0,1}, unit{1,0,0,1}, n{1,0,0,-1}, minus{-1,0,0,1};
    const dyad plus{0,1,0,0}, left{0,0,1,0};
    // In a scalar amplitude opposite chiralities need a mixed bracket.
    // The open chain between the two massless spinors has odd length.
    // p bar(p) = q bar(q) = 0, p bar(q) p = p and q bar(p) q = q.
    // Ordered spinors (1,0) and (0,1) select the lower left entry.
    for (dyad x : {p,q}) {
        const auto bar = x.a ? q : p;
        check(tr(x*bar)==0 && tr(x*x*x)==1 && x.c==0, "Scalar spinor reduction");
    }
    check(left.c==1, "Mixed bracket projection must not vanish identically");

    // The transverse vector polarizations span the off-diagonal dyads.
    // With the parent spin D and axis n, a trace reduces to Tr(D e f n^k).
    // Separate traces reduce to Tr(D n) Tr(e f n^k). Check both parities
    // of k before and after exchange. n^2 = 1 and n anticommutes with e,f.
    unsigned nonzero = 0;
    for (dyad D : {n,plus,left}) for (dyad e : {plus,left}) for (dyad f : {plus,left})
        for (bool odd : {false,true}) {
            const auto x = odd ? n : unit, y = odd ? minus : unit;
            const int single = tr(D*e*f*x), pair = tr(D*n)*tr(e*f*x);
            check(single + tr(D*f*e*y)==0 && pair + tr(D*minus)*tr(f*e*y)==0,
                  "Symmetric vector spin product survived");
            nonzero += single!=0 || pair!=0;
        }
    check(nonzero!=0 && tr(plus*left)+tr(left*plus)!=0, "Vector projection was vacuous");

    // The common singlet color factor cannot change the exchange sign.
    const hepcat::validation_detail::color_basis su3;
    for (const auto& a : su3.b) for (const auto& b : su3.b) {
        std::complex<int> ab{}, ba{};
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
            ab += a[i][j]*b[j][i];
            ba += b[i][j]*a[j][i];
        }
        check(ab==ba, "Antisymmetric singlet trace");
    }
}
} // namespace

int main(int argc, char** argv) try {
    spinor_check();
    const hepcat::model sm(argc>1 ? argv[1] : "models",1,"SM",4);
    unsigned open=0, zeros=0;
    auto examine = [&](string p, string a, string b, unsigned pairs, unsigned surviving) {
        const auto x = select_decay(sm,p,a,b);
        const auto count = std::count_if(x.states.begin(),x.states.end(),
            [](const auto& h) { return h.rule==decay_rule::allowed; });
        check(x.states.size()==pairs && count==surviving && x.products>0 &&
              bool(x.zero)==(surviving==0), "Wrong projection in "+p+" -> "+a+" "+b);
        ++open;
        if (x.zero) {
            ++zeros;
            const auto& amp=*x.zero;
            check(amp.str()=="0" && amp.plain_text()=="0" && amp.latex()=="0" &&
                  amp.mathematica(false)=="0" && amp.particle_count()==3, "Zero output");
            const string expected = hepcat::amp_expression("0",{sm.particle(p).mass,"0","0"}).mathematica();
            check(amp.mathematica()==expected, "External mass ordering");
        }
        return x;
    };

    for (string f : {"ne","nm","nl"}) {
        const auto g=sm.antiparticle(f);
        const auto x=examine("h",f,g,1,0);
        const auto y=select_decay(sm,"h",g,f);
        check(x.products==3 && x.states[0].rule==decay_rule::angular_momentum &&
              x.states[0].first==-1 && x.states[0].second==1 &&
              y.zero && y.states[0].first==1 && y.states[0].second==-1,
              "Chiral particle and antiparticle");
        examine("Z",f,g,1,1);
        const string l=f.substr(1);
        examine("W+",f,sm.antiparticle(l),2,2);
        examine("W-",l,g,2,2);
    }
    for (string a : {"A","G"}) {
        const auto z=examine("Z",a,a,4,0);
        check(z.products==(a=="A"?23u:12u), "Unexpected vector product count");
        for (const auto& h : z.states)
            check(h.rule==(h.first==h.second ? decay_rule::identical_bosons :
                                               decay_rule::angular_momentum), "Wrong exclusion");
        examine("h",a,a,4,2);
    }
    examine("h","Z","A",6,2);
    for (string f : {"e","m","l","u","d","c","s","b"}) {
        examine("h",f,sm.antiparticle(f),4,2);
        examine("Z",f,sm.antiparticle(f),4,4);
    }
    for (const auto& [u,d] : {std::pair{"u","d"}, std::pair{"c","s"}}) {
        examine("W+",u,sm.antiparticle(d),4,4);
        examine("W-",d,sm.antiparticle(u),4,4);
    }
    examine("t","b","W+",6,4);
    examine("T","B","W-",6,4);
    check(open==39 && zeros==5, "Model 1 decay coverage");

    auto reject=[&](string p,string a,string b) {
        try { (void)select_decay(sm,p,a,b); }
        catch (const std::invalid_argument&) {return;}
        throw std::logic_error("Unexpected decay accepted "+p+" -> "+a+" "+b);
    };
    reject("h","Z","Z");
    reject("A","A","A");
    reject("Z","A.+","A.-");
    reject("Z","ne","Nm");
    reject("h","ne","bad");
    std::cout<<open<<" open families, "<<zeros<<" exact zeros from spin and exchange\n";
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
