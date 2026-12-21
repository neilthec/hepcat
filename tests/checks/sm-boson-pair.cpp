#include "model.hpp"
#include "sm_boson_pair_internal.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_tensor_event.hpp"
#include "sm-boson-spin-common.hpp"
#ifdef CHECK_SPINAS_BOSON_PAIR
#include "boson_pair.hpp"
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
    int nc=0;
    boson_pair_result linear;
    std::map<spins,boson_pair_spin> circular;
    R born{};
    C ir[2]{},finite[2]{};
};
using grid=std::map<key,result>;
void test_bindings(const model& sm,const ew_inputs& in) {
    const auto gs=model_alpha_s(sm);
    moment_detail::tensor_event e(sm,in,90000,.3L,gs),other(sm,in,250000,-.4L,gs);
    const moment_detail::prepared_tensor f(amp_expression(
        "Plus[Times[LoopInputSpin,LoopS],LoopCosTheta]",{"0","0","0","0"}));
    for (const std::string k:{"LoopS","LoopCosTheta","D","EE","LoopInput","LoopInputX,Y","LoopInputCounter"}) {
        try {
            e.evaluate(f,{{"LoopInputCounter",{}}},{{k,1}});
            throw std::runtime_error("Accepted a reserved input "+k);
        } catch (const std::invalid_argument&) {}
    }
    compare(e.evaluate(f,{},{{"LoopInputSpin",1}}).finite,90000.3L,export_error,1.e-11L,"First event");
    compare(other.evaluate(f,{},{{"LoopInputSpin",-1}}).finite,-250000.4L,export_error,1.e-11L,"Second event");
    compare(e.evaluate(f,{},{{"LoopInputSpin",0}}).finite,.3L,export_error,1.e-11L,"Spin reset");
}

grid calculate(const model& sm,const ew_inputs& in,const std::string& mode) {
    test_bindings(sm,in);
    Algebra a(&sm.algebra());
    symbolic::inputs d(sm,a);
    const R pi=std::acos(-1.L),gs=model_alpha_s(sm);
    validation::parameters pars;
    for (const auto& [name,v]:symbolic::bindings(sm,in)) pars[name]=v;
    auto read=[&](Id node){return validation::evaluate_scalar(a,node,pars).real();};
    grid data;
    const bool weak=mode=="weak" || mode=="weak-signed";
    const std::vector<std::string> neutral{"AA","Ah","hh","Zh","AZ","ZZ"};
    const std::vector<std::string> charged{"W+A","W-A","W+h","W-h","W+Z","W-Z","W+W-"};
    for (const auto& pair:weak?charged:neutral) {
      std::vector<std::string> fields{"t","u","e","m","l","c","b","d","s"};
      if (pair=="W+W-") fields.insert(fields.end(),{"ne","nm","nl"});
      else if (weak) fields=pair[1]=='+'?std::vector<std::string>{"t","u","c","ne","nm","nl"}
                                         :std::vector<std::string>{"T","U","C","Ne","Nm","Nl"};
      for (const auto& field:fields) {
        if (mode=="quick" && (pair!="AA" || field!="u")) continue;
        const auto& f=sm.particle(field);
        const auto conf=boson_pair_detail::order(sm,pair,field);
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
#ifdef CHECK_SPINAS_BOSON_PAIR
        boson_pair_project::process proc(sm,pair,field,in);
#else
        boson_pair proc(sm,pair,field,in);
#endif
        for (int energy:{m+n>300?400:300,500,800}) {
            const R z=angle(energy),E=energy,s=E*E;
            auto& r=data[{pair,field,energy}];
            const R ei=(s+x*x-y*y)/(2*E),ef=(s+m*m-n*n)/(2*E);
            r.nc=f.color;
#ifdef CHECK_SPINAS_BOSON_PAIR
            const R kf=std::sqrt((s-(m+n)*(m+n))*(s-(m-n)*(m-n)))/(2*E);
            const R ki=std::sqrt((s-(x+y)*(x+y))*(s-(x-y)*(x-y)))/(2*E);
            const R a[]{ei,0,0,ki},b[]{E-ei,0,0,-ki};
            const R p[]{ef,kf*std::sqrt(1-z*z),0,kf*z},q[]{E-ef,-p[1],0,-p[3]};
            proc.set_scale(in.mz);
            proc.set_momenta(a,b,p,q);
            r.linear=proc.result();
#endif
#ifndef CHECK_SPINAS_BOSON_PAIR
            r.linear=proc.evaluate(s,z);
#endif
            const std::array<R,4> energies{ei,E-ei,ef,E-ef};
            const auto qed=soft_factor(masses,qs,energies,z);
            const R g=f.color==3?std::sqrt((4.L/3)*4*pi*gs):0.L;
            const auto qcd=soft_factor(masses,{0,0,g,-g},energies,z);
            for (const auto& [slot,v]:r.linear.linear) {
                compare(v.ew.uv,0,uv,2.e-10L,"EW UV");
                compare(v.qcd.uv,0,uv,2.e-10L,"QCD UV");
                compare(v.ew.ir,qed*v.ew.tree,soft,2.e-10L,"EW soft pole");
                compare(v.qcd.ir,qcd*v.qcd.tree,soft,2.e-10L,"QCD soft pole");
            }
            const R weight=(R)f.color/(incident(conf.first).size()*incident(conf.second).size());
            for (int h1:incident(conf.first)) for (int h2:incident(conf.second))
              for (int h3:{-1,1}) for (int h4:{-1,1}) {
#ifdef CHECK_SPINAS_BOSON_PAIR
                const auto value=proc.amp(h1,h2,h3,h4);
#else
                const auto value=r.linear.helicity(h1,h2,h3,h4);
#endif
                if ((!m && h3!=-sign) || (!n && h4!=sign)) {
                    if (value.ew.tree!=C{} || value.ew.finite!=C{})
                        throw std::runtime_error("Sterile spin contribution");
                    continue;
                }
                r.circular.emplace(spins{h1,h2,h3,h4},value);
                r.born+=weight*std::norm(value.ew.tree);
                for (int n:{0,1}) {
                    const auto v=n?value.qcd:value.ew;
                    r.ir[n]+=2*weight*std::conj(v.tree)*v.ir;
                    r.finite[n]+=2*weight*std::conj(v.tree)*v.finite;
                }
            }
#ifdef CHECK_SPINAS_BOSON_PAIR
            compare(proc.amp2(),r.born,export_error,1.e-12L,"SPINAS leading average");
            for (int n:{0,1}) {
                const auto v=proc.interference(n);
                compare(v.ir,r.ir[n],export_error,1.e-12L,"SPINAS pole average");
                compare(v.finite,r.finite[n],export_error,1.e-12L,"SPINAS finite average");
            }
#endif
            if (pair=="AA" && field=="u" && energy==500) {
                const auto f=sew_boson_pair(sm,pair,field,'x','y',-1,1);
                const auto v=r.linear.linear.at({'x','y',-1,1});
                moment_detail::tensor_event event(sm,in,s,z,gs);
                compare(event.evaluate(f.tree).finite,v.ew.tree,export_error,1.e-13L,"Fixed formula");
                compare(event.evaluate(f.qcd).finite,v.qcd.finite,export_error,1.e-12L,"Fixed QCD");
            }
            if (energy==500 && field=="u") {
#ifdef CHECK_SPINAS_BOSON_PAIR
                proc.set_scale(2*in.mz);
                proc.set_kinematics(s,z);
                const auto& alternate=proc.result();
#else
                const auto alternate=proc.evaluate(s,z,2*in.mz);
#endif
                for (const auto& [idx,v]:r.linear.linear) {
                    const auto& alt=alternate.linear.at(idx);
                    const auto d=2*std::log(2.L);
                    compare(alt.ew.finite,v.ew.finite+d*v.ew.ir,scale,2.e-10L,"EW scale");
                    compare(alt.qcd.finite,v.qcd.finite+d*v.qcd.ir,scale,2.e-10L,"QCD scale");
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
    std::set<std::tuple<key,std::string,std::string,int,int,int>> seen;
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
        if (!mg) {
            std::string group;
            if (!(row>>group) || (group!="ew" && group!="qcd")) throw std::runtime_error("Sector "+line);
            order=group=="qcd";
            if ((!order && (f=="t" || f=="T"))!=top) continue;
        }
        if (!seen.emplace(k,x,y,h,j,order).second) throw std::runtime_error("Repeated record "+line);
        auto number=[&](){R d;if (!(row>>d)) throw std::runtime_error("Bad row "+line);return d;};
        auto complex=[&](){const auto re=number();return C(re,number());};
        ct_value v;
        if (!averaged) {
            const auto& spin=linear?r.linear.linear.at({x.at(0),y.at(0),h,j}):
                r.circular.at({std::stoi(x),std::stoi(y),h,j});
            v=order?spin.qcd:spin.ew;
        }
        if (!mg) {
            compare(v.tree,complex(),signed_error,2.e-10L,line);
            compare(v.ir,complex(),signed_error,2.e-10L,line);
            compare(v.finite,complex(),signed_error,2.e-10L,line);
        } else {
            const auto b=2.L*r.nc*std::conj(v.tree);
            compare(averaged?r.born:r.nc*std::norm(v.tree),number(),external_error,2.e-8L,line,r.born);
            compare(averaged?r.ir[order]:b*v.ir,complex(),external_error,2.e-8L,line,r.born);
            compare(averaged?r.finite[order]:b*v.finite,complex(),external_error,2.e-8L,line,r.born);
        }
    }
    unsigned expected=0;
    for (const auto& [k,r]:data) {
        const bool heavy=std::get<1>(k)=="t" || std::get<1>(k)=="T";
        if (mg) {
            if (!order || r.nc==3) expected+=averaged?1:r.circular.size();
        } else {
            if (heavy==top) expected+=r.circular.size();
            if (r.nc==3 && !top) expected+=r.circular.size();
        }
    }
    if (seen.size()!=expected) throw std::runtime_error("Missing records "+path.string());
    std::cout<<path.filename()<<", "<<expected<<" checked"<<std::endl;
}
} // namespace

int main(int argc,char** argv) try {
    if (argc!=4) throw std::invalid_argument("Use models tests/checks quick|neutral|weak|neutral-signed|weak-signed");
    const model sm(argv[1],1,"SM",4);
    const auto in=model_ew_inputs(sm);
    const std::string mode=argv[3];
    const bool weak=mode=="weak" || mode=="weak-signed";
    const bool skip=mode=="weak-signed" || mode=="neutral-signed";
    if (mode!="neutral" && mode!="quick" && !skip && !weak)
        throw std::invalid_argument("Select quick, neutral, weak, neutral-signed or weak-signed");
    const auto data=calculate(sm,in,mode);
    const std::string prefix=weak?"charged-current-boson-":"neutral-charged-";
    const dir refs=dir(argv[2])/(prefix+"reference");
    const dir mg=dir(argv[2])/(prefix+"madloop");
    for (bool linear:{true,false}) {
        check(data,refs/(linear?"reference.csv":"circular.csv"),in.mz,linear,false);
        if (mode!="quick") check(data,refs/(linear?"physical-top.csv":"physical-top-circular.csv"),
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
