// Run once against the native API and again inside its generated SPINAS project.
#include "sm_ww_virtual.hpp"
#include "model.hpp"
#ifdef CHECK_WW_SPINAS
#include "ww.hpp"
#endif
#include "sm-ww-grid.hpp"

namespace {
using namespace ww_checks;
using terms=ww_virtual_terms<ct_value>;
const std::map<std::string,ww_vertex<ct_value> terms::*> members{
    {"one",&terms::one},{"two",&terms::two},{"three",&terms::three},{"contact",&terms::contact}
};
using grid=std::map<event,ww_virtual_result>;
void references(const grid& data,const std::string& root) {
    errors tree,full,dual,total,projected,averages;
    rows(root+"/ew-ww-box-reference/reference.csv",0,true,41,
         [&](event key,ww_spins h,const auto&,const auto& values,const auto& text) {
        const auto spin=data.at(key).helicity(h);
        unsigned i=0;
        tree.compare(spin.born,values.at(i++),text);
        auto next=[&]() {
            const R pole=values.at(i++),re=values.at(i++),im=values.at(i++);
            const R a=values.at(i++),b=values.at(i++);
            return ct_value{{},pole,C(a,b),C(re,im)};
        };
        ct_value sum{};
        for (std::string channel:{"one","two","three","contact"}) {
            const auto& part=spin.*members.at(channel);
            dual.check(part.projected,next(),"dual "+channel+" "+text);
            const auto expected=next();
            full.check(part.full,expected,"full "+channel+" "+text);
            sum=sum+expected;
        }
        total.check(spin.boxes,sum,"sum "+text);
        require(i==values.size(),"Reference column mismatch");
    });
    std::cout<<data.size()*36<<" signed Feynman cases. Maximum absolute differences, Born "<<tree.max
             <<", dual "<<dual.max<<", full parts "<<full.max<<", sum "<<total.max<<"\n";
    for (bool fixed:{true,false}) {
        const auto file=fixed?"helicity.csv":"averaged.csv";
        rows(root+"/ew-ww-box-madloop/"+file,members.size(),fixed,6,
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
    std::cout<<"MadLoop dual projections / averaged Born, "<<36*members.size()*data.size()<<" fixed spins "
             <<projected.max<<", "<<members.size()*data.size()<<" spin averages "<<averages.max<<"\n";
    errors signed_sum,fixed_full,averaged_full;
    rows(root+"/ew-ww-box-reference/total.csv",0,true,6,
         [&](event key,ww_spins h,const auto&,const auto& v,const auto& text) {
        const auto a=data.at(key).helicity(h);
        signed_sum.compare(a.born,v[0],"signed Born "+text);
        signed_sum.check(a.loop,{{},v[1],{v[2],v[3]},{v[4],v[5]}},"signed total "+text);
    });
    for (bool fixed:{true,false}) {
        const auto file=fixed?"helicity.csv":"averaged.csv";
        rows(root+"/ew-ww-full-madloop/"+file,0,fixed,14,
             [&](event key,ww_spins h,const auto&,const auto& v,const auto& text) {
            const auto& point=data.at(key);
            R born=point.born;
            auto value=point.loop;
            if (fixed) {
                const auto spin=point.helicity(h);
                born=spin.born*spin.born;
                value=2*spin.born*spin.loop;
            }
            auto& error=fixed?fixed_full:averaged_full;
            error.compare(born,v[0],text+" Born",point.born);
            error.compare(0,C(v[1],v[10]),text+" double pole",point.born);
            error.compare(value.uv+value.ir,C(v[7],v[11]),text+" single pole",point.born);
            error.compare(value.ir,C(v[8],v[12]),text+" eikonal prediction",point.born);
            error.compare(value.finite,C(v[9],v[13]),text+" finite",point.born,1.e-10L);
        });
    }
    std::cout<<"Maximum signed total "<<signed_sum.max<<"\n"
             <<"Full MadLoop plus independent OS terms / averaged Born, "
             <<36*data.size()<<" spins "<<fixed_full.max<<", "
             <<data.size()<<" averages "<<averaged_full.max<<"\n";

}

#ifndef CHECK_WW_SPINAS
void replay(const model& sm,const grid& data) {
    errors error;
    unsigned cases=0;
    for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
        const ww_spins h{i,j,l,r};
        const auto form=sew_ww_virtual(sm,"e",h);
        for (const auto& [key,event]:data) {
            const auto beam=std::get<0>(key);
            const R E=std::get<1>(key),z=std::get<2>(key);
            if ((E!=500 || z!=.3L) && h!=ww_spins{-1,1,0,0}) continue;
            auto in=model_ew_inputs(sm);
            if (beam=='x') in.masses[6]=35;
            auto eval=[&](const amp_expression& x){return evaluate_ww_expression(x,sm,in,E*E,z);};
            const auto v=event.helicity(h);
            error.compare(eval(form.born).finite,v.born,"symbolic Born");
            error.check(eval(form.loop),v.loop,"symbolic complete loop");
            ++cases;
            if (E!=500 || z!=.3L || h!=ww_spins{-1,1,0,0}) continue;
            auto term=[&](const auto& f,const auto& p) {
                error.check(eval(f.projected),p.projected,"symbolic dual");
                error.check(eval(f.full),p.full,"symbolic full");
            };
            term(form.one,v.one); term(form.two,v.two);
            term(form.three,v.three); term(form.contact,v.contact);
        }
    }
    for (const std::string b:{"m","l"}) {
        auto in=model_ew_inputs(sm);
        in.scale*=1.25L;
        const ww_virtual process(sm,b,in);
        const ww_spins h{-1,1,0,0};
        const auto form=sew_ww_virtual(sm,b,h);
        const auto spin=process.evaluate(250000,.25L).helicity(h);
        error.check(evaluate_ww_expression(form.loop,sm,in,250000,.25L),spin.loop,b+" complete");
    }
    std::cout<<cases<<" symbolic replays, separate terms and two other lepton beams, maximum "
             <<error.max<<"\n";
}
grid points(const model& sm) {
    grid data;
    errors uv,ir,scale;
    for (char b:{'e','x'}) {
        auto in=model_ew_inputs(sm);
        if (b=='x') in.masses[6]=35;
        const ww_virtual process(sm,"e",in);
        in.scale*=2;
        const ww_virtual doubled(sm,"e",in);
        const R m=in.masses[6],w=in.mw;
        const R pi=std::acos(-1.L);
        auto cusp=[&](R x,bool timelike=false){
            const R y=std::acosh(x);
            return C(y,timelike?-pi:0)/std::tanh(y);
        };
        for (int E:{400,500,750}) for (R z:{-.64L,.3L,.79L}) {
            const R s=E*E;
            auto& v=data[{b,E,z}];
            v=process.evaluate(s,z);
            const auto other=doubled.evaluate(s,z);
            const R d=z*std::sqrt((s/4-m*m)*(s/4-w*w));
            const C soft=in.alpha/(2*pi)*(cusp(s/(2*m*m)-1,true)+cusp(s/(2*w*w)-1,true)
                -2.L+2.L*(cusp((s/4-d)/(m*w))-cusp((s/4+d)/(m*w))));
            for (unsigned i=0;i<36;++i) {
                const auto& x=v.amplitudes[i];
                const auto& y=other.amplitudes[i];
                uv.compare(x.loop.uv,0,"UV cancellation");
                ir.compare(x.loop.ir,soft*x.born,"total infrared pole");
                scale.compare(y.loop.finite-x.loop.finite,std::log(4.L)*x.loop.ir,"scale");
            }
        }
    }
    std::cout<<"Maximum UV, infrared and scale residuals "<<uv.max<<", "<<ir.max<<", "<<scale.max<<"\n";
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
        v=code.full_result();
        error.check(code.full_interference(),v.loop,"SPINAS interference");
        v.born=code.amp2();
        for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
            const ww_spins h{i,j,l,r};
            auto& x=v.amplitudes.at(18*(i>0)+9*(j>0)+3*(1+l/2)+1+r/2);
            x.loop=code.full_amp(h);
            const auto born=code.amp(h);
            error.compare(born,x.born,"SPINAS tree");
            x.born=born.real();
        }
    }
    bool rejected=false;
    bool bad=false;
    try {code.set_kinematics(1,0);} catch (const std::invalid_argument&) {bad=true;}
    require(bad,"Expected rejection below threshold");
    try {code.full_amp({-1,1,0,0});} catch (const std::logic_error&) {rejected=true;}
    require(rejected,"Stale virtual amplitude after bad kinematics");
    std::cout<<"SPINAS spin amplitudes and interference error "<<error.max<<"\n";
    return data;
}
#endif
} // namespace

int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Supply models and tests/checks directories");
    const model sm(argv[1],1,"SM",4);
    std::cout<<std::unitbuf<<std::setprecision(12);
    const auto data=points(sm);
    references(data,argv[2]);
#ifndef CHECK_WW_SPINAS
    replay(sm,data);
#endif
} catch (const std::exception& error) {
    std::cerr<<error.what()<<"\n";
    return 1;
}
