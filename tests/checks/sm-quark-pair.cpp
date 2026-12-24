// test_sm_quark_pair models tests/checks [all | direct | elastic | partners | charged | inverse]
#ifdef CHECK_SPINAS_QUARK_PAIR
#include "quark_pair.hpp"
#endif
#include "sm_quark_pair.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_semileptonic_inputs.hpp"
#include "model.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using C=std::complex<R>;
using std::string;
using spin=std::array<int,4>;
using point=std::tuple<string,string,int,int>;
const R pi=std::acos(-1.L);
R worst=0;
std::pair<string,string> active;
std::map<std::pair<string,string>,R> errors;
std::map<std::pair<string,string>,std::array<unsigned,2>> checks;
void require(bool ok,const string& reason) {
    if (!ok) throw std::runtime_error(reason);
}
void compare(C x,C y,R scale,const string& name) {
    const R error=std::abs(x-y)/scale;
    if (!(scale>0 && error<2.e-10L)) {
        std::cerr<<name<<" computed "<<x<<" expected "<<y<<" scaled "<<error<<'\n';
        throw std::runtime_error(name);
    }
    worst=std::max(worst,error);
    errors[active]=std::max(errors[active],error);
}
R angle(int E) {
    if (E==500) return .4L;
    if (E==800) return -.27L;
    throw std::runtime_error("Unknown test energy");
}
template<class F> void all_spins(F f) {
    for (int i:{-1,1}) for (int j:{-1,1}) for (int k:{-1,1}) for (int l:{-1,1}) f(spin{i,j,k,l});
}
template<class T> T coefficient(const quark_color<T>& c,int index) {
    if (index==1) return c.singlet;
    if (index==8) return c.octet;
    throw std::runtime_error("Unknown color coefficient");
}
ct_value loop(const quark_pair_spin& x,const string& sector,int color) {
    if (sector=="ew") return coefficient(x.ew,color);
    if (sector=="mixed") return coefficient(x.mixed,color);
    if (sector=="qcd") return coefficient(x.qcd,color);
    throw std::runtime_error("Unknown coupling order");
}

// Independent soft operator. Each signed cusp multiplies -T_i.T_j.
// In the t channel rotate the two diagonal eigenvalues by the color
// crossing matrix. The u channel follows by color conservation.
struct soft {
    C photon;
    R factor;
    C direct,t,u;
    soft(const std::array<R,4>& m,const std::array<R,4>& q,R s,R z,R alpha,R as) {
        const R root=std::sqrt(s);
        auto sq=[](R x){return x*x;};
        auto energy=[&](int i){return (s+sq(m[i])-sq(m[i^1]))/(2*root);};
        auto momentum=[&](int i){return std::sqrt(sq(energy(i))-sq(m[i]));};
        auto cusp=[&](int i,int j) {
            const bool same=i/2==j/2;
            const R c=same?-1:((i^j)&1?-z:z);
            const R chi=std::acosh((energy(i)*energy(j)-c*momentum(i)*momentum(j))/(m[i]*m[j]));
            return C(chi,same?-pi:0)/std::tanh(chi)-1.L;
        };
        factor=as/(2*pi);
        direct=cusp(0,1)+cusp(2,3);
        t=cusp(0,2)+cusp(1,3);
        u=cusp(0,3)+cusp(1,2);
        for (int i=0;i<4;++i) for (int j=i+1;j<4;++j)
            photon-=alpha/(2*pi)*q[i]*q[j]*cusp(i,j);
    }
    C gluon(quark_color<R> b,int color) const {
        if (color==1) return factor*(4.L/3*direct*b.singlet+2.L/9*(t-u)*b.octet);
        return factor*((t-u)*b.singlet+(-direct/6.L+7.L/6*t+u/3.L)*b.octet);
    }
    C check(const quark_pair_spin& x,const string& sector,int color) const {
        if (sector=="ew") return photon*coefficient(x.electroweak,color);
        if (sector=="qcd") return gluon(x.strong,color);
        return photon*coefficient(x.strong,color)+gluon(x.electroweak,color);
    }
};

struct samples {
    const model& sm;
    const string group;
    std::map<point,quark_pair_result> events;
    void sample(const string& b,const string& f) {
        active={b,f};
        const auto in=model_ew_inputs(sm);
        const auto as=model_alpha_s(sm);
        const bool charged=group=="charged";
        const bool weak=group=="weak";
        const bool transfer=group=="transfer" || weak;
        const auto mode=weak?quark_channel::weak_transfer:transfer?quark_channel::transfer:
                        charged?quark_channel::charged:quark_channel::neutral;
#ifdef CHECK_SPINAS_QUARK_PAIR
        quark_pair_project::process p(sm,b,f,in,mode);
#else
        quark_pair p(sm,b,f,in,mode);
#endif
        const auto m=p.masses();
        auto charge=[&](const string& x){return sm.particle(x).pdg%2?-1.L/3:2.L/3;};
        auto mate=[&](const string& x){return charged?(charge(x)>0?-1.L/3:2.L/3):charge(x);};
        auto particle=[&](const string& x){return sm.particle(x).name==x;};
        auto signed_charge=[&](const string& x){return particle(x)?charge(x):-charge(x);};
        std::array<R,4> q{charge(b),-mate(b),-charge(f),mate(f)};
        if (transfer) q={signed_charge(b),signed_charge(f),-signed_charge(b),-signed_charge(f)};
        if (weak) {
            for (int j:{0,1}) {
                const auto& name=j?f:b;
                const auto& other=pair_detail::charged::transition(sm,sm.particle(name)).partner;
                q[j+2]=particle(name)?-charge(other.name):charge(other.name);
            }
        }
        for (int E:{500,800}) for (int scale:{1,2}) {
            const R mu=scale*in.mz,s=E*E,z=angle(E);
#ifdef CHECK_SPINAS_QUARK_PAIR
            auto energy=[&](int i){return (s+m[i]*m[i]-m[i^1]*m[i^1])/(2*E);};
            auto momentum=[&](int i){return std::sqrt(energy(i)*energy(i)-m[i]*m[i]);};
            const R a=momentum(0),k=momentum(2),x=k*std::sqrt(1-z*z);
            const ldouble p1[]{energy(0),0,0,a},p2[]{energy(1),0,0,-a};
            const ldouble p3[]{energy(2),x,0,k*z},p4[]{energy(3),-x,0,-k*z};
            p.set_scale(mu);
            p.set_momenta(p1,p2,p3,p4);
            const auto& result=p.result();
            compare(p.amp2(),result.average.tree(),result.average.tree(),"SPINAS Born");
#else
            const auto result=p.evaluate(s,z,mu);
#endif
            events.emplace(point{b,f,E,scale},result);
            soft expected(m,q,s,z,in.alpha,as);
            if (transfer) {
                // Current endpoints carry the (13)(24) basis. The cusp
                // phases follow the physical momenta before recoupling.
                std::swap(expected.direct,expected.t);
                if (particle(b)==particle(f)) std::swap(expected.t,expected.u);
            }
            const R norm=std::sqrt(result.average.tree());
            all_spins([&](spin h) {
#ifdef CHECK_SPINAS_QUARK_PAIR
                const auto v=p.amp(h);
#else
                const auto v=result.helicity(h);
#endif
                for (int c:{1,8}) for (string order:{"ew","mixed","qcd"}) {
                    const auto y=loop(v,order,c);
                    compare(y.uv,0,norm,"UV pole");
                    compare(y.ir,expected.check(v,order,c),norm,"Soft matrix");
                    if (scale==2) {
                        const auto first=events.at(point{b,f,E,1}).helicity(h);
                        const auto beta=order=="qcd"?7*as/(4*pi)*coefficient(v.strong,c):0;
                        compare(y.finite-loop(first,order,c).finite,std::log(4.L)*(y.ir+beta),
                                norm,"MS-bar scale variation");
                    }
                }
            });
        }
    }
    void check(const string& path,bool mg,bool average,bool subset) {
        std::ifstream input(path);
        string row;
        require(bool(std::getline(input,row)),"Missing reference "+path);
        std::set<std::tuple<point,spin,string,int>> seen;
        const R mz=model_ew_inputs(sm).mz;
        while (std::getline(input,row)) {
            std::replace(row.begin(),row.end(),',',' ');
            std::istringstream r(row);
            string b,f;
            R E,z,mu;
            require(bool(r>>b>>f>>E>>z>>mu),"Invalid kinematic row");
            if (group=="charged") {b.resize(1); f.resize(1);}
            const int scale=std::lround(mu/mz);
            point k{b,f,int(E),scale};
            auto event=events.find(k);
            if (subset && event==events.end()) continue;
            require(event!=events.end() && E==int(E) && std::abs(angle(E)-z)<1.e-15L &&
                    std::abs(mu-scale*mz)<1.e-11L,"Unexpected kinematics "+row);
            spin h{};
            if (!average) for (auto& x:h) require(bool(r>>x) && (x==1 || x==-1),"Missing spin");
            const auto& result=event->second;
            active={b,f};
            const R rate=result.average.tree();
            if (mg) {
                require(seen.emplace(k,h,"all",0).second,"Duplicate MadLoop row");
                ++checks[active][average];
                const auto v=average?result.average:result.summed(h);
                const R norm=average?rate:36*rate;
                for (auto x:v.born) {
                    R y;
                    require(bool(r>>y),"Truncated Born row");
                    compare(x,y,norm,"MadLoop Born order");
                }
                for (auto x:v.virt) {
                    R a,b,c,d;
                    require(bool(r>>a>>b>>c>>d),"Truncated virtual row");
                    compare(x.ir,C(a,b),norm,"MadLoop pole");
                    compare(x.finite,C(c,d),norm,"MadLoop virtual");
                }
            } else {
                const auto v=result.helicity(h);
                string order;
                int color;
                R e,g=0,a,b,c,d;
                require(bool(r>>order>>color>>e),"Truncated color projection");
                require(seen.emplace(k,h,order,color).second,"Duplicate color row");
                if (group=="direct") {
                    if (color==8) std::swap(g,e);
                } else require(bool(r>>g),"Missing strong tree");
                require(bool(r>>a>>b>>c>>d),"Missing virtual amplitude");
                const auto x=loop(v,order,color);
                const auto norm=std::max(std::sqrt(rate)*1.e-3L,std::abs(e)+std::abs(g));
                compare(coefficient(v.electroweak,color),e,norm,"EW Born");
                compare(coefficient(v.strong,color),g,norm,"Strong Born");
                compare(x.ir,C(a,b),norm,"Signed infrared amplitude");
                compare(x.finite,C(c,d),norm,"Signed finite amplitude");
            }
            string extra;
            require(!(r>>extra),"Unexpected CSV columns");
        }
        const auto expected=events.size()*(average?1:mg?16:96);
        require(seen.size()==expected,"Incomplete fixture "+path);
        std::cout<<group<<" "<<seen.size()<<" rows, worst scaled discrepancy "<<worst<<" ("<<path<<")\n";
    }
};
} // namespace

int main(int argc,char** argv) try {
    require(argc==4,"Pass models, tests/checks and group");
    const model sm(argv[1],1,"SM",4);
    const string dir=argv[2],selection=argv[3];
    const bool quick=selection=="quick";
    const auto rejected=[](auto run){
        try {run();} catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Unexpectedly accepted an invalid pairing");
    };
    rejected([&]{sew_pair_weak(sm,"u","c",{-1,1,-1,1});});
    rejected([&]{sew_pair_virtual(sm,"u","c",{-1,1,-1,1});});
    rejected([&]{sew_quark_pair(sm,"u","u",{-1,1,-1,1},quark_channel::charged);});
    rejected([&]{sew_quark_pair(sm,"u","U",{-1,1,-1,1},quark_channel::transfer);});
    rejected([&]{sew_quark_pair(sm,"u","s",{-1,1,-1,1},quark_channel::charged);});
    rejected([&]{sew_quark_pair(sm,"e","m",{-1,1,-1,1});});
    rejected([&]{sew_quark_pair(sm,"u","c",{-1,0,-1,1});});
    const std::map<string,std::vector<string>> groups{
        {"direct",{"uc","us","ut","ub","dc","ds","dt","db","ct","cb","st","sb"}},
        {"elastic",{"uu","dd","cc","ss","tt","bb"}},
        {"partners",{"ud","cs","tb"}},
        {"charged",{"uc","ut","cu","ct","tu","tc"}}};
    if (selection=="transfer" || selection=="weak") {
        std::ifstream input(dir+"/averaged.csv");
        string row;
        require(bool(std::getline(input,row)),"Missing transfer grid");
        std::set<std::pair<string,string>> pairs;
        while (std::getline(input,row)) {
            std::replace(row.begin(),row.end(),',',' ');
            std::istringstream r(row);
            string b,f;
            require(bool(r>>b>>f),"Invalid beam names");
            pairs.emplace(b,f);
        }
        require(!pairs.empty(),"Empty transfer grid");
        samples test{sm,selection,{}};
        for (const auto& [b,f]:pairs) {
            std::cout<<"Checking "<<b<<" "<<f<<std::endl;
            test.sample(b,f);
        }
        test.check(dir+"/reference.csv",false,false,false);
        test.check(dir+"/helicity.csv",true,false,false);
        test.check(dir+"/averaged.csv",true,true,false);
        std::cout<<"process\tstatus\tmax_scaled_error\tfixed_spin_count\taverage_count\tsigned_count\n";
        for (auto pair:pairs) {
            const auto& [b,f]=pair;
            require(checks.at(pair)==std::array<unsigned,2>{64,4},"Incomplete transfer");
            auto outgoing=[&](const string& x) {
                if (selection=="transfer") return x;
                const auto& p=sm.particle(x);
                const auto& other=pair_detail::charged::transition(sm,p).partner;
                return x==p.name?other.name:other.antiname;
            };
            std::cout<<b<<" "<<f<<" -> "<<outgoing(b)<<" "<<outgoing(f)<<"\tcompared\t"<<std::setprecision(17)
                     <<errors.at(pair)<<"\t64\t4\t384\n";
        }
        return 0;
    }
    const bool inverse=selection=="inverse" || selection=="inverse-direct" || selection=="inverse-partners" || selection=="inverse-charged";
    require(quick || inverse || selection=="all" || groups.count(selection),"Unknown fixture group");
    for (const auto& [group,pairs]:groups) {
        if (inverse && group=="elastic") continue;
        if (inverse && selection!="inverse" && selection!="inverse-"+group) continue;
        if (!inverse && selection!=group && selection!="all" && !(quick && group=="direct")) continue;
        samples test{sm,group,{}};
        auto oriented=pairs;
        if (inverse) for (auto& pair:oriented) {
            std::swap(pair[0],pair[1]);
            if (group=="charged") for (auto& label:pair)
                label=string("dsb").at(string("uct").find(label));
        }
        for (const auto& pair:oriented) {
            if (quick && pair!="uc") continue;
            std::cout<<"Checking "<<group<<" "<<pair<<std::endl;
            test.sample(pair.substr(0,1),pair.substr(1));
        }
        const string ref=group=="direct"?"reference":group;
        test.check(dir+"/quark-pair-reference/"+ref+".csv",false,false,quick);
        const auto prefix=dir+"/quark-pair-madloop/"+(group=="direct"?"":group+"-");
        test.check(prefix+"helicity.csv",true,false,quick);
        test.check(prefix+"averaged.csv",true,true,quick);
        if (inverse) {
            for (const auto& pair:oriented) {
                const string b=pair.substr(0,1), f=pair.substr(1);
                std::cout<<"Verified pair "<<b<<" "<<f<<" "
                         <<std::setprecision(17)<<errors.at({b,f})<<" "
                         <<checks.at({b,f})[0]<<" "<<checks.at({b,f})[1]<<"\n";
            }
        }
    }
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
