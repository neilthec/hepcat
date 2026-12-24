#include "sm_neutrino_boson.hpp"
#include "model.hpp"
#ifdef CHECK_SPINAS_NEUTRINO_BOSON
#include "neutrino_boson.hpp"
#endif
#include <algorithm>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>

namespace {
using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using C=ct_value::number;
using directory=std::filesystem::path;
struct prediction {
    neutrino_boson_result linear;
    std::map<std::pair<int,int>,ct_value> spin;
    R born{},square{};
    C cross{};
};
using key=std::tuple<std::string,std::string,int>;
using grid=std::map<key,prediction>;
R max_signed{},max_uv{},max_ir{},max_madloop{},max_scale{};
void compare(C x,C ref,R& largest,R bound,const std::string& test,R scale=1) {
    const auto diff=std::abs(x-ref)/scale;
    if (!(diff<=bound)) {
        std::cerr<<test<<", got "<<x<<", expected "<<ref<<", scaled "<<diff<<'\n';
        throw std::runtime_error("Neutral-boson comparison failed");
    }
    largest=std::max(largest,diff);
}
std::vector<int> spins(char x) {
    if (x=='A') return {-2,2};
    if (x=='Z') return {-2,0,2};
    return {0};
}
R cosine(int e) {
    if (e==300) return .3L;
    if (e==500) return -.4L;
    if (e==800) return .27L;
    throw std::runtime_error("Unknown energy");
}
grid calculate(const model& sm,ew_inputs in,bool quick) {
    grid out;
    for (std::string pair:{"Zh","ZZ","Ah","AA","AZ","hh"}) for (std::string nu:{"ne","nm","nl"}) {
        if (quick && (pair!="Zh" || nu!="ne")) continue;
        std::cout<<"Checking "<<pair<<" to "<<nu<<" and its antiparticle"<<std::endl;
#ifdef CHECK_SPINAS_NEUTRINO_BOSON
        neutrino_boson_project::process proc(sm,pair,nu,in);
        const auto mass=[&](char p){return p=='Z'?in.mz:p=='h'?in.mh:0.L;};
#else
        neutrino_boson proc(sm,pair,nu,in);
#endif
        for (int E:{300,500,800}) {
            const R z=cosine(E),s=E*E;
            auto& r=out[{pair,nu,E}];
#ifdef CHECK_SPINAS_NEUTRINO_BOSON
            const R m=mass(pair[0]),n=mass(pair[1]),L=E;
            const R k=std::sqrt((s-(m+n)*(m+n))*(s-(m-n)*(m-n)))/(2*L);
            const R a[]{(s+m*m-n*n)/(2*L),0,0,k},b[]{L-a[0],0,0,-k};
            const R p[]{L/2,L/2*std::sqrt(1-z*z),0,L/2*z},q[]{L/2,-p[1],0,-p[3]};
            proc.set_scale(in.mz);
            proc.set_momenta(a,b,p,q);
            r.linear=proc.result();
            auto amp=[&](int x,int y,int h=-1){return proc.amp(x,y,h,1);};
#else
            r.linear=proc.evaluate(s,z);
            auto amp=[&](int x,int y,int h=-1){return r.linear.helicity(x,y,h,1);};
#endif
            for (auto [idx,v]:r.linear.linear) {
                compare(v.uv,0,max_uv,1.e-10L,"UV");
                compare(v.ir,0,max_ir,1.e-10L,"IR");
            }
            for (int x:spins(pair[0])) for (int y:spins(pair[1])) {
                auto v=amp(x,y);
                r.spin.emplace(std::make_pair(x,y),v);
                if (auto f=amp(x,y,1);f.tree!=C{} || f.finite!=C{})
                    throw std::runtime_error("Unexpected right-handed neutrino");
                r.born+=std::norm(v.tree);
                r.square+=std::norm(v.finite);
                r.cross+=2.L*std::conj(v.tree)*v.finite;
            }
            const R count=r.spin.size();
            r.born/=count;
            r.square/=count;
            r.cross/=count;
#ifdef CHECK_SPINAS_NEUTRINO_BOSON
            compare(proc.amp2(),r.born?r.born:r.square,max_signed,1.e-13L,"Polarization sum");
            compare(proc.interference().finite,r.cross,max_signed,1.e-13L,"Interference");
#endif
            if (E==500 && nu=="ne") {
#ifdef CHECK_SPINAS_NEUTRINO_BOSON
                proc.set_scale(2*in.mz);
                proc.set_kinematics(s,z);
                const auto& alternate=proc.result();
#else
                const auto alternate=proc.evaluate(s,z,2*in.mz);
#endif
                for (auto [idx,v]:r.linear.linear)
                    compare(v.finite,alternate.linear.at(idx).finite,max_scale,1.e-10L,"Scale");
            }
        }
    }
    return out;
}

void check_csv(const grid& data,const directory& path,R mz,bool tree,bool mg,bool average,
               bool linear=false) {
    std::ifstream in(path);
    std::string line;
    if (!std::getline(in,line)) throw std::runtime_error("Missing "+path.string());
    std::set<std::tuple<key,std::string,std::string>> rows;
    while (std::getline(in,line)) {
        if (line.empty()) continue;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream stream(line);
        std::string pair,nu,x,y;
        R e,z,mu;
        if (!(stream>>pair>>nu>>e>>z>>mu) || e!=int(e) || std::abs(z-cosine(e))>1.e-15L ||
            std::abs(mu-mz)>1.e-10L) throw std::runtime_error("Unexpected grid "+line);
        const key k{pair,nu,e};
        if (!data.count(k)) continue;
        const auto& r=data.at(k);
        ct_value v;
        if (!average) {
            int a,b;
            if (!(stream>>x>>y>>a>>b) || a!=-1 || b!=1) throw std::runtime_error("Final spin "+line);
            v=linear?r.linear.linear.at({x.at(0),y.at(0)}):r.spin.at({std::stoi(x),std::stoi(y)});
        }
        if (!rows.emplace(k,x,y).second) throw std::runtime_error("Duplicate spin "+line);
        auto read=[&](){R n;if (!(stream>>n)) throw std::runtime_error("Bad row "+line);return n;};
        auto complex=[&](){auto b=read();return C(b,read());};
        if (!mg) {
            compare(v.tree,tree?complex():C{},max_signed,5.e-11L,line);
            compare(v.finite,complex(),max_signed,5.e-11L,line);
        } else if (tree) {
            compare(average?r.born:std::norm(v.tree),read(),max_madloop,2.e-8L,line,r.born);
            compare(average?C{}:2.L*std::conj(v.tree)*v.ir,complex(),max_madloop,2.e-8L,line,r.born);
            compare(average?r.cross:2.L*std::conj(v.tree)*v.finite,complex(),max_madloop,2.e-8L,line,r.born);
        } else {
            compare(average?r.square:std::norm(v.finite),read(),max_madloop,2.e-8L,line,r.square);
        }
    }
    unsigned expected=0;
    for (const auto& [k,r]:data)
        if ((r.born!=0)==tree) expected+=average?1:r.spin.size();
    if (rows.size()!=expected) throw std::runtime_error("Missing records "+path.string());
    std::cout<<path.filename()<<", "<<expected<<" checked\n";
}
} // namespace

int main(int argc,char** argv) try {
    if (argc!=4) throw std::invalid_argument("Use models tests/checks quick|all");
    const model sm(argv[1],1,"SM",4);
    auto in=model_ew_inputs(sm);
    const std::string mode=argv[3];
    if (mode!="all" && mode!="quick") throw std::invalid_argument("Use quick or all");
    // Direct physical MadLoop grids from finite-crossed/neutrino.py
    // and neutrino_virtual.py, at the first eight-node angle. Average
    // over the incident boson only. The neutrino beam is left handed.
    for (const auto& [pair,ref]:std::map<std::string,R>{
            {"AA",0.00020571819278485728L},{"ZZ",0.23998048855907209L},
            {"Zh",0.006816226560039691L}}) {
        constexpr R z=-0.768231885198029L;
#ifdef CHECK_SPINAS_NEUTRINO_BOSON
        const neutrino_boson_project::transfer transfer(sm,pair,"ne",false);
        const R value=transfer.weight(250000.L,z);
#else
        const neutrino_boson transfer(sm,pair,"ne",in,neutrino_channel::scattering);
        R value=0;
        for (const auto& [state,v]:transfer.evaluate(250000.L,z).linear) {
            if (std::abs(v.uv)+std::abs(v.ir)>1.e-9L)
                throw std::runtime_error("Unexpected pole in neutrino transfer");
            value+=pair=="AA"?std::norm(v.finite):std::norm(v.tree)+2*std::real(std::conj(v.tree)*v.finite);
        }
        value/=pair=="AA"?2:3;
#endif
        compare(value,ref,max_madloop,2.e-8L,"Physical transfer "+pair,ref);
    }
    const auto data=calculate(sm,in,mode=="quick");
    const directory refs=directory(argv[2])/"neutrino-boson-reference";
    const directory mg=directory(argv[2])/"neutrino-boson-madloop";
    for (bool tree:{true,false}) {
        if (!tree && mode=="quick") continue;
        check_csv(data,refs/(tree?"born.csv":"reference.csv"),in.mz,tree,false,false,true);
        check_csv(data,refs/(tree?"born-circular.csv":"circular.csv"),in.mz,tree,false,false);
        const std::string prefix=tree?"tree-":"induced-";
        check_csv(data,mg/(prefix+"helicity.csv"),in.mz,tree,true,false);
        check_csv(data,mg/(prefix+"averaged.csv"),in.mz,tree,true,true);
    }
    std::cout<<"Checked "<<data.size()<<" events. Maximum absolute UV "<<max_uv<<", IR "<<max_ir
             <<", scale drift "<<max_scale<<", signed difference "<<max_signed
             <<", MadLoop difference per leading average "<<max_madloop<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
