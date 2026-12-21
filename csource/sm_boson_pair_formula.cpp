#include "sm_boson_pair_sewing.hpp"

namespace hepcat::sm_loop {
static boson_pair_expression assemble(const model& sm,const std::string& pair,
        const std::string& field,char first,char second,int h3,int h4,bool dynamic) {
    using namespace boson_pair_detail;
    const auto mode=order(sm,pair,field);
    if (std::abs(h3)!=1 || std::abs(h4)!=1)
        throw std::invalid_argument("Expected both physical fermion spin signs");
    Algebra a(&sm.algebra());
    input k{a,sm,mode,symbolic::inputs(sm,a)};
    k.set_spin(dynamic?k.read("LoopInputFermion"):S(h3>0),
               dynamic?k.read("LoopInputAntifermion"):S(h4>0));
    const auto m=k.mass(mode.first),n=k.mass(mode.second);
    const S q=sqrt((k.s-(m+n)*(m+n))*(k.s-(m-n)*(m-n)))/(2*k.E);
    const auto X=k.incoming(mode.first,first,(k.s+m*m-n*n)/(2*k.E),q,1);
    const auto Y=k.incoming(mode.second,second,(k.s+n*n-m*m)/(2*k.E),q,-1);
    const auto t=k.r2+m*m-(k.s+k.r2-k.c2)*(k.s+m*m-n*n)/(2*k.s)+k.dir*2*q*k.kf*k.z;
    const auto u=k.r2+k.c2+m*m+n*n-k.s-t;
    auto channel=[&](bool gluon){
        return dressing{k,gluon,{}}.project(X,Y,t,u);
    };
    const auto [tree,ew]=channel(false);
    const S qcd=sm.particle(mode.row).color==3?channel(true).second:S(0);
    auto formula=[&](S b){
        for (char p:{first,second}) if (p=='y') b=b*k.read("I");
        return amp_expression(a,b.get(a),{sm.particle(X.field).mass,sm.particle(Y.field).mass,
                  sm.particle(mode.final3()).mass,sm.particle(mode.final4()).mass});
    };
    return {formula(tree),formula(ew),formula(qcd)};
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
