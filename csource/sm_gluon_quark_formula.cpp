#include "sm_gluon_quark_internal.hpp"
#include "sm_boson_transfer.hpp"
#include "sm_gluon_coupling.hpp"

namespace hepcat::sm_loop {
namespace gluon_quark_detail {
using namespace boson_pair_detail;

// One external gluon contributes its MS coupling variation and half
// its residue. The massless two-point moment is scaleless. Keep its
// distinct UV and IR coefficients, including all massive triplets.
S external_gluon(input& k,S gs) {
    auto& a=k.a;
    const Id zero=a.integer(0);
    const auto pi=k.read("Pi");
    const auto massless=k.get(a.call("LoopB0",{zero,zero,zero}));
    const auto uv=k.get(a.call("LoopB0",{zero,k.mh2.get(a),k.mh2.get(a)}))-
        k.get(a.call("LoopPairMassLog",{k.mass("h").get(a),k.s.get(a)}));
    S change=33*(massless-uv);
    for (const auto& f:k.sm.particles()) if (f.color==3 && f.spin2==1) {
        const Id m=k.square(f.name).get(a);
        change=change+2*(uv-k.get(a.call("LoopB0",{zero,m,m})));
    }
    return gs*gs*change/(96*pi*pi);
}

struct adjoint {
    input& k;
    dressing& projection_line;
    S gs;
    // The ordered pair has an antisymmetric commutator contribution.
    // K.J vanishes only after joining the two equal-mass external ends.
    std::pair<S,S> central(const state& x,const state& y) {
        const auto& a=x.v;
        const auto& b=y.v;
        const auto j=k.dot(a,b)*(x.k-y.k)+2*k.dot(a,y.k)*b-2*k.dot(b,x.k)*a;
        const auto& row=k.mode.row;
        const auto g=k.couplings("G.+");
        const auto tree=-gs*k.vector(g,j)/k.s;
        auto& d=projection_line;
        const auto z=d.residue(row);
        const auto spin=[&](unsigned i,unsigned l,mat m){return k.spin.sandwich(i,l,m);};
        auto loop=-gs*(d.vertex({"G.+",k.s,k.K,j},row,row,k.c2,k.r2,k.p,k.q,spin)
                  +k.vector({g[0]*z[0],g[1]*z[1]},j))/k.s;
        if (d.strong) {
            const auto insertion=k.get(ew_detail::gluon_transverse(k.sm,k.a,k.s.get(k.a)));
            const auto right=k.leg({"G.+",k.s,-1*k.K,k.dual(g)});
            const auto left=k.get(ew_detail::gluon_triplet(k.sm,k.a,{k.leg(x),k.leg(y),right}));
            loop=loop+tree*insertion-left/k.s;
        }
        return {tree,loop};
    }

    std::vector<std::pair<S,S>> project(const state& x,const state& y,S t,S u,bool two) {
        auto& d=projection_line;
        const auto [bt,vt]=d.channel(x,y,t);
        const auto [bu,vu]=d.channel(y,x,u);
        auto shift=(d.external(x)+d.external(y))*k.get(k.a.exact(mpq_class(1,2)));
        if (d.strong) shift=shift+(two?2:1)*external_gluon(k,gs);
        if (!two) {
            S closed;
            if (d.strong && !charged(x.field) && y.field!="A.+")
                closed=-k.triplet(x,y,"G.+",k.dual(k.couplings("G.+")))/k.s;
            return {{bt+bu,d.boxes(x,y,t,u)+vt+vu+closed+shift*(bt+bu)}};
        }
        const auto [bs,vs]=central(x,y);
        const auto singlet=d.strong?S(0):k.closed(x,y);
        return {{bt+bs,d.boxes(x,y,t,u,1)+vt+vs+shift*(bt+bs)},
                {bu-bs,d.boxes(x,y,t,u,2)+vu-vs+shift*(bu-bs)},
                {S(0),d.boxes(x,y,t,u,3)+singlet}};
    }
};

static gluon_quark_expression assemble(const model& sm,const std::string& pair,
        const std::string& field,char first,char second,int h3,int h4,bool dynamic) {
    const auto mode=gluon_quark_detail::order(sm,pair,field);
    if (std::abs(h3)!=1 || std::abs(h4)!=1)
        throw std::invalid_argument("Expected both physical fermion spin signs");
    Algebra a(&sm.algebra());
    input k{a,sm,mode,symbolic::inputs(sm,a)};
    const auto gs=k.get(gluon_detail::strong_coupling(sm,a));
    auto prepare=[&]() -> transfer_frame {
        if (mode.transfer) {
            auto frame=prepare_transfer(k,first,second,h3,h4,dynamic);
            // The single-adjoint tensor basis takes the charged vector
            // first, or the gluon first for neutral bosons. Interchange
            // both the insertions and the associated open-line invariants.
            if (charged(mode.second) || (mode.second=="G.+" && mode.first!="G.+" &&
                                        !charged(mode.first))) {
                std::swap(frame.first,frame.second);
                std::swap(frame.direct,frame.crossed);
            }
            return frame;
        }
        k.set_spin(dynamic?k.read("LoopInputFermion"):S(h3>0),
                   dynamic?k.read("LoopInputAntifermion"):S(h4>0));
        const auto m=k.mass(mode.first),n=k.mass(mode.second);
        const S q=sqrt((k.s-(m+n)*(m+n))*(k.s-(m-n)*(m-n)))/(2*k.E);
        const auto X=k.incoming(mode.first,first,(k.s+m*m-n*n)/(2*k.E),q,1);
        const auto Y=k.incoming(mode.second,second,(k.s+n*n-m*m)/(2*k.E),q,-1);
        const auto t=k.r2+m*m-(k.s+k.r2-k.c2)*(k.s+m*m-n*n)/(2*k.s)+k.dir*2*q*k.kf*k.z;
        const auto u=k.r2+k.c2+m*m+n*n-k.s-t;
        return {X,Y,t,u};
    };
    const auto [X,Y,t,u]=prepare();
    auto channel=[&](bool gluon){
        dressing d{k,gluon,{}};
        return adjoint{k,d,gs}.project(X,Y,t,u,X.field=="G.+" && Y.field=="G.+");
    };
    const auto ew=channel(false),qcd=channel(true);
    auto formula=[&](S b){
        for (char p:{first,second}) if (p=='y') b=b*k.read("I");
        if (mode.transfer)
            return amp_expression(a,b.get(a),{sm.particle(mode.first).mass,sm.particle(mode.incident()).mass,
                      sm.particle(mode.second).mass,sm.particle(mode.scattered()).mass});
        return amp_expression(a,b.get(a),{sm.particle(X.field).mass,sm.particle(Y.field).mass,
                  sm.particle(mode.final3()).mass,sm.particle(mode.final4()).mass});
    };
    gluon_quark_expression result;
    for (unsigned i=0;i<ew.size();++i)
        result.push_back({formula(ew[i].first),formula(ew[i].second),formula(qcd[i].second)});
    return result;
}

gluon_quark_expression all_spins(const model& sm,const std::string& pair,const std::string& field) {
    return assemble(sm,pair,field,'*','*',-1,1,true);
}
} // namespace gluon_quark_detail

gluon_quark_expression sew_gluon_quark(const model& sm,const std::string& pair,
        const std::string& field,char first,char second,int h3,int h4) {
    if (first=='*' || second=='*') throw std::invalid_argument("Select two linear polarizations");
    return gluon_quark_detail::assemble(sm,pair,field,first,second,h3,h4,false);
}
} // namespace hepcat::sm_loop
