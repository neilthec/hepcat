// Run once against the native API and again inside its generated SPINAS project.
#include "sm_ww_neutral.hpp"
#include "model.hpp"
#ifdef CHECK_WW_SPINAS
#include "ww.hpp"
#endif
#include "sm-ww-grid.hpp"

namespace {
using namespace ww_checks;
using terms=ww_neutral_terms<ct_value>;
const std::map<std::string,ww_vertex<ct_value> terms::*> members{
    {"fermion",&terms::fermion},{"boson",&terms::boson},{"photon",&terms::photon}
};
using grid=std::map<event,ww_neutral_result>;
void references(const grid& data,const std::string& root) {
    errors tree,full,dual,total,projected,averages;
    using slot=std::pair<event,ww_spins>;
    std::map<slot,ct_value> shifts;
    rows(root+"/ew-ww-neutral-shifts/reference.csv",0,true,9,
         [&](event key,ww_spins h,const auto&,const auto& v,const auto& text) {
        const auto x=data.at(key).helicity(h);
        auto next=[&](unsigned j){return ct_value{{},v[j],v[j+3],C(v[j+1],v[j+2])};};
        tree.compare(x.exchange,v[0],text+" neutral tree");
        full.check(x.bosonic,next(1),"bosonic "+text);
        full.check(x.external,next(5),"external "+text);
        shifts[{key,h}]=next(1)+next(5);
    });
    rows(root+"/ew-ww-neutral-reference/reference.csv",0,true,23,
         [&](event key,ww_spins h,const auto&,const auto& values,const auto& text) {
        const auto spin=data.at(key).helicity(h);
        unsigned i=0;
        tree.compare(spin.born,values.at(i++),text);
        auto next=[&](bool soft) {
            const R pole=values.at(i++),re=values.at(i++),im=values.at(i++);
            const R a=soft?values.at(i++):0,b=soft?values.at(i++):0;
            return ct_value{{},pole,C(a,b),C(re,im)};
        };
        ct_value sum=shifts.at({key,h});
        for (std::string channel:{"fermion","boson","photon"}) {
            const auto& part=spin.*members.at(channel);
            dual.check(part.projected,next(channel=="photon"),"dual "+channel+" "+text);
            const auto expected=next(channel=="photon");
            full.check(part.full,expected,"full "+channel+" "+text);
            sum=sum+expected;
        }
        total.check(spin.loop,sum,"sum "+text);
        require(i==values.size(),"Reference column mismatch");
    });
    std::cout<<data.size()*36<<" signed Feynman cases. Maximum absolute differences, Born "<<tree.max
             <<", dual "<<dual.max<<", full parts "<<full.max<<", sum "<<total.max<<"\n";
    for (bool fixed:{true,false}) {
        const auto file=fixed?"helicity.csv":"averaged.csv";
        rows(root+"/ew-ww-neutral-madloop/"+file,members.size(),fixed,6,
             [&](event key,ww_spins h,const auto& channel,const auto& v,const auto& text) {
            const auto& point=data.at(key);
            const auto member=members.at(channel);
            R born=point.born;
            auto value=(point.*member).projected;
            if (fixed) {
                const auto spin=point.helicity(h);
                born=spin.born*spin.born;
                value=2*spin.born*(spin.*member).projected;
            }
            auto& error=fixed?projected:averages;
            error.compare(born,v[0],text+" Born",point.born);
            error.compare(0,v[1],text+" double pole",point.born);
            error.compare(value.uv+value.ir,C(v[2],v[5]),text+" single pole",point.born);
            error.compare(value.finite,C(v[3],v[4]),text+" finite",point.born);
        });
    }
    std::cout<<"MadLoop dual projections / averaged Born, "<<108*data.size()<<" fixed spins "
             <<projected.max<<", "<<3*data.size()<<" spin averages "<<averages.max<<"\n";
}

#ifndef CHECK_WW_SPINAS
void replay(const model& sm,const grid& data) {
    errors error;
    for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
        const ww_spins h{i,j,l,r};
        const auto form=sew_ww_neutral(sm,"e",h);
        for (const auto& [key,event]:data) {
            const auto beam=std::get<0>(key);
            const R E=std::get<1>(key),z=std::get<2>(key);
            auto in=model_ew_inputs(sm);
            if (beam=='x') in.masses[6]=35;
            auto eval=[&](const amp_expression& x){return evaluate_ww_expression(x,sm,in,E*E,z);};
            const auto v=event.helicity(h);
            error.compare(eval(form.born).finite,v.born,"symbolic Born");
            error.compare(eval(form.exchange).finite,v.exchange,"symbolic exchange");
            error.check(eval(form.loop),v.loop,"symbolic current");
            if (E!=500 || z!=.3L) continue;
            error.check(eval(form.bosonic),v.bosonic,"symbolic bosonic shifts");
            error.check(eval(form.external),v.external,"symbolic lepton shifts");
            auto term=[&](const auto& f,const auto& p) {
                error.check(eval(f.projected),p.projected,"symbolic dual");
                error.check(eval(f.full),p.full,"symbolic full");
            };
            term(form.fermion,v.fermion); term(form.boson,v.boson);
            term(form.photon,v.photon);
        }
    }
    for (const std::string b:{"m","l"}) {
        auto in=model_ew_inputs(sm);
        in.scale*=1.25L;
        const ww_neutral process(sm,b,in);
        const ww_spins h{-1,1,0,0};
        const auto form=sew_ww_neutral(sm,b,h);
        for (R z:{-.85L,.25L,.995L}) {
            const auto spin=process.evaluate(250000,z).helicity(h);
            error.check(evaluate_ww_expression(form.loop,sm,in,250000,z),spin.loop,b+" current");
        }
    }
    std::cout<<"648 symbolic replays, separate terms and two other lepton beams, maximum "
             <<error.max<<"\n";
}
grid points(const model& sm) {
    grid data;
    errors ir,scale,angular,trees;
    for (char b:{'e','x'}) {
        auto in=model_ew_inputs(sm);
        if (b=='x') in.masses[6]=35;
        const ww_neutral process(sm,"e",in);
        const ww_current charged(sm,"e",in);
        in.scale*=2;
        const ww_neutral doubled(sm,"e",in);
        const R m=in.masses[6];
        const R unit=in.alpha/(4*std::acos(-1.L));
        for (int E:{400,500,750}) for (R z:{-.64L,.3L,.79L}) {
            const R s=E*E;
            auto& v=data[{b,E,z}];
            v=process.evaluate(s,z);
            const auto other=doubled.evaluate(s,z);
            const auto cc=charged.evaluate(s,z);
            const R chi=std::acosh(s/(2*m*m)-1);
            const C soft=2*unit*C(chi,-std::acos(-1.L))/std::tanh(chi);
            for (unsigned i=0;i<36;++i) {
                const auto& x=v.amplitudes[i];
                const auto& y=other.amplitudes[i];
                const C exchange=x.exchange;
                trees.compare(x.exchange+cc.amplitudes[i].exchange,x.born,"tree partition");
                // Eliminate the Higgs tree between the photonic UV residue
                // u (B_vector + 4 B_h) and the local -u (2 B_vector + 4 B_h).
                angular.compare(3.L*(x.photon.full.finite-x.photon.projected.finite)
                                +2.L*x.photon.full.uv,-4*unit*exchange,"photon angular term");
                ir.compare(x.external.ir,-2*unit*exchange,"incident pole");
                ir.compare(x.bosonic.ir,-2*unit*exchange,"outgoing pole");
                ir.compare(x.loop.ir,(soft-4*unit)*exchange,"timelike soft pole");
                scale.compare(y.loop.finite-x.loop.finite,std::log(4.L)*(x.loop.uv+x.loop.ir),"scale");
            }
        }
    }
    std::cout<<"Maximum tree partition and photon angular residuals "<<trees.max<<", "<<angular.max<<"\n";
    std::cout<<"Maximum soft and scale residuals "<<ir.max<<", "<<scale.max<<"\n";
    return data;
}
#else
grid points(const model& sm) {
    grid data;
    ww_project::pair code(sm);
    errors error;
    for (int E:{400,500,750}) for (R z:{-.64L,.30L,.79L}) {
        code.set_kinematics(E*E,z);
        auto& v=data[{'e',E,z}];
        v=code.neutral_result();
        error.check(code.neutral_interference(),v.loop,"SPINAS interference");
        v.born=code.amp2();
        for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
            const ww_spins h{i,j,l,r};
            auto& x=v.amplitudes.at(18*(i>0)+9*(j>0)+3*(1+l/2)+1+r/2);
            x.loop=code.neutral_amp(h);
            const auto born=code.amp(h);
            error.compare(born,x.born,"SPINAS tree");
            x.born=born.real();
        }
    }
    bool rejected=false;
    bool bad=false;
    try {code.set_kinematics(1,0);} catch (const std::invalid_argument&) {bad=true;}
    require(bad,"Expected rejection below threshold");
    try {code.neutral_amp({-1,1,0,0});} catch (const std::logic_error&) {rejected=true;}
    require(rejected,"Stale neutral current after bad kinematics");
    std::cout<<"SPINAS spin amplitudes and interference error "<<error.max<<"\n";
    return data;
}
#endif
} // namespace

int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Supply models and tests/checks directories");
    const model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(12);
    const auto data=points(sm);
    references(data,argv[2]);
#ifndef CHECK_WW_SPINAS
    replay(sm,data);
#endif
} catch (const std::exception& error) {
    std::cerr<<error.what()<<"\n";
    return 1;
}
