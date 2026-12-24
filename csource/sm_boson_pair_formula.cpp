#include "sm_boson_pair_sewing.hpp"
#include "sm_boson_transfer.hpp"

namespace hepcat::sm_loop {
static boson_pair_expression assemble(const model& sm,const std::string& pair,
        const std::string& field,char first,char second,int h3,int h4,bool dynamic,
        const running_yukawas* yukawa=nullptr) {
    using namespace boson_pair_detail;
    const auto mode=order(sm,pair,field);
    if (std::abs(h3)!=1 || std::abs(h4)!=1)
        throw std::invalid_argument("Expected both physical fermion spin signs");
    Algebra a(&sm.algebra());
    input k{a,sm,mode,symbolic::inputs(sm,a)};
    if (mode.transfer) {
        if (yukawa) throw std::invalid_argument("Expected on-shell transfer inputs");
        return transfer_projection(k,first,second,h3,h4,dynamic);
    }
    k.set_spin(dynamic?k.read("LoopInputFermion"):S(h3>0),
               dynamic?k.read("LoopInputAntifermion"):S(h4>0));
    const auto m=k.mass(mode.first),n=k.mass(mode.second);
    const S q=sqrt((k.s-(m+n)*(m+n))*(k.s-(m-n)*(m-n)))/(2*k.E);
    const auto X=k.incoming(mode.first,first,(k.s+m*m-n*n)/(2*k.E),q,1);
    const auto Y=k.incoming(mode.second,second,(k.s+n*n-m*m)/(2*k.E),q,-1);
    const auto t=k.r2+m*m-(k.s+k.r2-k.c2)*(k.s+m*m-n*n)/(2*k.s)+k.dir*2*q*k.kf*k.z;
    const auto u=k.r2+k.c2+m*m+n*n-k.s-t;
    auto channel=[&](bool gluon){
        return dressing{k,gluon,{},yukawa}.project(X,Y,t,u);
    };
    auto formula=[&](S b){
        for (char p:{first,second}) if (p=='y') b=b*k.read("I");
        return amp_expression(a,b.get(a),{sm.particle(X.field).mass,sm.particle(Y.field).mass,
                  sm.particle(mode.final3()).mass,sm.particle(mode.final4()).mass});
    };
    if (yukawa) {
        const auto [tree,qcd]=channel(true);
        return {formula(tree),formula(S(0)),formula(qcd)};
    }
    const auto [tree,ew]=channel(false);
    const S qcd=sm.particle(mode.row).color==3?channel(true).second:S(0);
    return {formula(tree),formula(ew),formula(qcd)};
}

yukawa_qcd_expression sew_boson_pair_qcd(const model& sm,const std::string& pair,
        const std::string& field,const running_yukawas& y) {
    if (sm.particle(field).color!=3)
        throw std::invalid_argument("Running QCD Yukawas require an outgoing quark pair");
    auto f=assemble(y.vertices(sm),pair,field,'*','*',-1,1,true,&y);
    return {std::move(f.tree),std::move(f.qcd)};
}

boson_pair_expression sew_boson_pair(const model& sm,const std::string& pair,
        const std::string& field,char first,char second,int h3,int h4) {
    if (first=='*' || second=='*') throw std::invalid_argument("Select two linear polarizations");
    return assemble(sm,pair,field,first,second,h3,h4,false);
}

boson_pair_expression boson_pair_detail::all_spins(const model& sm,const std::string& pair,
                                                   const std::string& field) {
    return assemble(sm,pair,field,'*','*',-1,1,true);
}
} // namespace hepcat::sm_loop
