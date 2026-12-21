#include "model.hpp"
#include "sm_gluon_quark_internal.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_tensor_event.hpp"
#include "sm-boson-spin-common.hpp"
#ifdef CHECK_SPINAS_GLUON_QUARK
#include "gluon_quark.hpp"
#endif
#include <algorithm>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>

namespace {
using namespace hepcat;
using namespace hepcat::sm_loop;
struct result {
    gluon_quark_result linear;
    std::map<spins,gluon_quark_colors> circular;
    gluon_quark_spin avg{};
};
using grid=std::map<key,result>;
grid calculate(const model& sm,const ew_inputs& in,const std::string& mode) {
    Algebra a(&sm.algebra());
    symbolic::inputs d(sm,a);
    const R pi=std::acos(-1.L),gs=model_alpha_s(sm);
    validation::parameters pars;
    for (const auto& [name,v]:symbolic::bindings(sm,in)) pars[name]=v;
    auto read=[&](Id node){return validation::evaluate_scalar(a,node,pars).real();};
    grid data;
    for (const std::string pair:{"GG","GA","GZ","Gh","W+G","W-G"}) {
      std::vector<std::string> fields{"t","u","c","d","s","b"};
      if (pair=="W+G") fields={"t","u","c"};
      if (pair=="W-G") fields={"T","U","C"};
      const int gluons=pair=="GG"?2:1;
      const R loop_weight=gs/(4*pi);
      for (const auto& field:fields) {
        if (mode=="quick" && (pair!="GG" || field!="u")) continue;
        const auto conf=gluon_quark_detail::order(sm,pair,field);
        auto mass=[&](const std::string& name){return read(d.mass(name));};
        auto charge=[&](const std::string& name){
            if (name=="W+" || name=="W-") return name=="W+"?read(d.e):-read(d.e);
            const auto& particle=sm.particle(name);
            if (particle.spin2!=1 || particle.mass=="0") return 0.L;
            return read(d.coupling(particle,particle,"A.+").first);
        };
        const R x=mass(conf.first),y=mass(conf.second),m=mass(conf.final3()),n=mass(conf.final4());
        const R sign=conf.reversed?-1:1;
        const std::array<R,4> masses{x,y,m,n};
        const std::array<R,4> qs{charge(conf.first),charge(conf.second),-sign*charge(conf.final3()),
                                 sign*charge(conf.final4())};
        std::cout<<"Checking "<<pair<<" with "<<field<<" in slot three"<<std::endl;
#ifdef CHECK_SPINAS_GLUON_QUARK
        gluon_quark_project::process proc(sm,pair,field,in);
#else
        gluon_quark proc(sm,pair,field,in);
#endif
        for (int energy:{m+n>300?400:300,500,800}) {
            const R z=angle(energy),E=energy,s=E*E;
            auto& r=data[{pair,field,energy}];
            const R ei=(s+x*x-y*y)/(2*E),ef=(s+m*m-n*n)/(2*E);
#ifdef CHECK_SPINAS_GLUON_QUARK
            const R kf=std::sqrt((s-(m+n)*(m+n))*(s-(m-n)*(m-n)))/(2*E);
            const R ki=std::sqrt((s-(x+y)*(x+y))*(s-(x-y)*(x-y)))/(2*E);
            const R p1[]{ei,0,0,ki},p2[]{E-ei,0,0,-ki};
            const R p[]{ef,kf*std::sqrt(1-z*z),0,kf*z},q[]{E-ef,-p[1],0,-p[3]};
            proc.set_scale(in.mz);
            proc.set_momenta(p1,p2,p,q);
            r.linear=proc.result();
#endif
#ifndef CHECK_SPINAS_GLUON_QUARK
            r.linear=proc.evaluate(s,z);
#endif
            const std::array<R,4> energies{ei,E-ei,ef,E-ef};
            const auto qed=soft_factor(masses,qs,energies,z);
            const R weight=4.L/(r.linear.linear.size()*(gluons==2?64:8));
            for (const auto& [slot,v]:r.linear.linear) for (const auto& c:v) {
                compare(c.ew.uv,0,uv,2.e-10L,"EW UV");
                compare(c.qcd.uv,0,uv,2.e-10L,"QCD UV");
                compare(c.ew.ir2,0,soft,2.e-10L,"EW double pole");
                compare(c.ew.ir,qed*c.tree,soft,2.e-10L,"EW soft pole");
                compare(c.qcd.ir2,-3*gluons*loop_weight*c.tree,soft,2.e-10L,"QCD double pole");
            }
            for (int h1:incident(conf.first)) for (int h2:incident(conf.second))
              for (int h3:{-1,1}) for (int h4:{-1,1}) {
#ifdef CHECK_SPINAS_GLUON_QUARK
                const auto value=proc.amp(h1,h2,h3,h4);
#else
                const auto value=r.linear.helicity(h1,h2,h3,h4);
#endif
                r.circular.emplace(spins{h1,h2,h3,h4},value);
                const auto contribution=interfere(value);
                r.avg.tree+=weight*contribution.tree;
                const auto fold=[&](auto& out,const auto& v) {
                    out.ir2+=weight*v.ir2;
                    out.ir+=weight*v.ir;
                    out.finite+=weight*v.finite;
                };
                fold(r.avg.ew,contribution.ew);
                fold(r.avg.qcd,contribution.qcd);
            }
            const auto controls=r.linear.sum();
            compare(controls.tree,r.avg.tree,export_error,1.e-11L,"Tree average");
            compare(controls.qcd.finite,r.avg.qcd.finite,export_error,1.e-11L,"QCD average");
            compare(controls.ew.finite,r.avg.ew.finite,export_error,1.e-11L,"EW average");
#ifdef CHECK_SPINAS_GLUON_QUARK
            compare(proc.amp2(),r.avg.tree,export_error,1.e-11L,"SPINAS leading average");
            for (int n:{0,1}) {
                const auto v=proc.interference(n);
                const auto target=n?r.avg.qcd:r.avg.ew;
                compare(v.ir2,target.ir2,export_error,1.e-11L,"SPINAS double pole");
                compare(v.ir,target.ir,export_error,1.e-11L,"SPINAS pole average");
                compare(v.finite,target.finite,export_error,1.e-11L,"SPINAS finite average");
            }
#endif
            if (pair=="GG" && field=="u" && energy==500) {
                const auto f=sew_gluon_quark(sm,pair,field,'x','y',-1,1);
                const auto v=r.linear.linear.at({'x','y',-1,1});
                moment_detail::tensor_event event(sm,in,s,z,gs);
                for (unsigned i=0;i<3;++i) {
                    compare(event.evaluate(f.at(i).tree).finite,v[i].tree,export_error,1.e-13L,"Fixed formula");
                    const auto w=event.evaluate_laurent(f.at(i).qcd);
                    compare(w.ir2,v[i].qcd.ir2,export_error,1.e-12L,"Fixed double pole");
                    compare(w.finite,v[i].qcd.finite,export_error,1.e-12L,"Fixed QCD");
                }
            }
            if (energy==500 && (field=="u" || field=="U")) {
#ifdef CHECK_SPINAS_GLUON_QUARK
                proc.set_scale(2*in.mz);
                proc.set_kinematics(s,z);
                const auto& alternate=proc.result();
#else
                const auto alternate=proc.evaluate(s,z,2*in.mz);
#endif
                for (const auto& [idx,values]:r.linear.linear) for (unsigned i=0;i<values.size();++i) {
                    const auto& v=values[i];
                    const auto& alt=alternate.linear.at(idx)[i];
                    const R d=2*std::log(2.L);
                    compare(alt.ew.finite,v.ew.finite+d*v.ew.ir,scale,2.e-10L,"EW scale");
                    compare(alt.qcd.ir,v.qcd.ir+d*v.qcd.ir2,scale,2.e-10L,"QCD scale pole");
                    const auto shift=d*(v.qcd.ir+3.5L*gluons*loop_weight*v.tree+d*v.qcd.ir2/2.L);
                    compare(alt.qcd.finite,v.qcd.finite+shift,scale,2.e-10L,"QCD scale");
                }
            }
        }
      }
    }
    return data;
}

void check(const grid& data,const dir& path,R mu,bool linear,bool top,bool mg=false,
           bool averaged=false,int order=0) {
    std::ifstream in(path);
    std::string line;
    if (!std::getline(in,line)) throw std::runtime_error("Missing "+path.string());
    std::set<std::tuple<key,std::string,std::string,int,int,int,int>> seen;
    while (std::getline(in,line)) {
        if (line.empty()) continue;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string pair,f,x,y;
        R E,z,scale;
        if (!(row>>pair>>f>>E>>z>>scale) || E!=int(E) || std::abs(z-angle(E))>1.e-15L ||
            std::abs(scale-mu)>1.e-10L) throw std::runtime_error("Unknown grid "+line);
        const key k{pair,f,E};
        if (!data.count(k)) continue;
        const auto& r=data.at(k);
        int h=0,j=0;
        if (!averaged && !(row>>x>>y>>h>>j)) throw std::runtime_error("Bad spins "+line);
        unsigned color=0;
        if (!mg) {
            std::string group;
            if (!(row>>group>>color) || (group!="ew" && group!="qcd")) throw std::runtime_error("Sector "+line);
            order=group=="qcd";
            if ((!order && (f=="t" || f=="T"))!=top) continue;
        }
        if (!seen.emplace(k,x,y,h,j,order,color).second) throw std::runtime_error("Repeated record "+line);
        auto number=[&](){R d;if (!(row>>d)) throw std::runtime_error("Bad row "+line);return d;};
        auto complex=[&](){const auto re=number();return C(re,number());};
        gluon_quark_spin c;
        if (!averaged) {
            const auto& spin=linear?r.linear.linear.at({x.at(0),y.at(0),h,j}):
                r.circular.at({std::stoi(x),std::stoi(y),h,j});
            c=mg?interfere(spin):spin.at(color-1);
        } else c=r.avg;
        const auto& v=order?c.qcd:c.ew;
        if (!mg) {
            compare(c.tree,complex(),signed_error,2.e-10L,line);
            compare(v.ir2,complex(),signed_error,2.e-10L,line);
            compare(v.ir,complex(),signed_error,2.e-10L,line);
            compare(v.finite,complex(),signed_error,2.e-10L,line);
            const auto pi=std::acos(-1.L);
            compare(v.finite-pi*pi/6*v.ir2,complex(),signed_error,2.e-10L,line);
        } else {
            const auto norm=std::abs(r.avg.tree);
            compare(c.tree,number(),external_error,2.e-8L,line,norm);
            compare(v.ir2,complex(),external_error,2.e-8L,line,norm);
            compare(v.ir,complex(),external_error,2.e-8L,line,norm);
            compare(v.finite,complex(),external_error,2.e-8L,line,norm);
        }
    }
    unsigned expected=0;
    for (const auto& [k,r]:data) {
        const bool heavy=std::get<1>(k)=="t" || std::get<1>(k)=="T";
        if (mg) expected+=averaged?1:r.circular.size();
        else expected+=r.circular.size()*(std::get<0>(k)=="GG"?3:1)*((heavy==top)+(!top));
    }
    if (seen.size()!=expected) throw std::runtime_error("Missing records "+path.string());
    std::cout<<path.filename()<<", "<<expected<<" checked"<<std::endl;
}
} // namespace

int main(int argc,char** argv) try {
    if (argc!=4) throw std::invalid_argument("Use models tests/checks quick|full|signed");
    const model sm(argv[1],1,"SM",4);
    const auto in=model_ew_inputs(sm);
    const std::string mode=argv[3];
    const bool skip=mode=="signed";
    if (mode!="full" && mode!="quick" && !skip) throw std::invalid_argument("Select quick, full or signed");
    const auto data=calculate(sm,in,mode);
    const std::string prefix="gluon-quark-";
    const dir refs=dir(argv[2])/(prefix+"reference");
    const dir mg=dir(argv[2])/(prefix+"madloop");
    for (bool linear:{true,false}) {
        check(data,refs/(linear?"reference.csv":"circular.csv"),in.mz,linear,false);
        check(data,refs/(linear?"physical-top.csv":"physical-top-circular.csv"),
                                 in.mz,linear,true);
    }
    if (!skip) for (int n:{0,1}) for (bool avg:{false,true})
        check(data,mg/(std::string(n?"qcd-":"ew-")+(avg?"averaged.csv":"helicity.csv")),
              in.mz,false,false,true,avg,n);
    std::cout<<data.size()<<" events. Max absolute UV "<<uv<<", IR residual "<<soft
             <<", scale residual "<<scale<<", signed difference "<<signed_error
             <<", projection residual "<<export_error;
    if (!skip) std::cout<<", MadLoop per Born "<<external_error;
    std::cout<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
