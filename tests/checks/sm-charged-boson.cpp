#include "sm_charged_boson_point.hpp"
#ifdef CHECK_SPINAS_CHARGED_BOSON
#include "charged_boson.hpp"
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace {
using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
using spin=std::array<int,4>;
using key=std::tuple<std::string,R,R>;
struct sample {
    std::map<std::string,neutral_spin> linear;
    std::map<spin,neutral_spin> circular;
    std::map<spin,neutral_interference> fixed;
    neutral_interference diagram{-1,{},{}},madloop{-1,{},{}};
};

void check(bool v,const std::string& why) {if (!v) throw std::runtime_error(why);}
C read_complex(std::istream& s) {
    R x,y;
    if (!(s>>x>>y)) throw std::runtime_error("Missing complex amplitude");
    return {x,y};
}

std::map<key,sample> read(const std::filesystem::path& dir,R scale) {
    std::map<key,sample> samples;
    for (std::string group:{"reference","madloop"}) for (std::string name:{"reference","circular","helicity","averaged"}) {
        const bool mg=group=="madloop";
        if (name!="averaged" && mg!=(name=="helicity")) continue;
        const auto path=dir/("charged-boson-"+group)/(name+".csv");
        std::ifstream f(path);
        std::string line;
        check(bool(std::getline(f,line)),path.string());
        unsigned n=0;
        while (std::getline(f,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream in(line);
            std::string process;
            R e,z,mu;
            in>>process>>e>>z>>mu;
            check(in && std::abs(mu-scale)<1.e-9L,"Kinematics in "+line);
            auto& r=samples[{process,e,z}];
            std::string label(4,' ');
            spin h{};
            if (name=="reference") for (char& c:label) in>>c;
            else if (name!="averaged") for (int& j:h) in>>j;
            if (name=="averaged" || mg) {
                R born;
                in>>born;
                auto ir=read_complex(in),v=read_complex(in);
                neutral_interference t{born,v,ir};
                if (name=="averaged") {
                    auto& average=mg?r.madloop:r.diagram;
                    check(average.born<0,"Duplicate average");
                    average=t;
                } else check(r.fixed.emplace(h,t).second,"Duplicate helicity");
            } else {
                auto b=read_complex(in),ir=read_complex(in),v=read_complex(in);
                neutral_spin t{b,v,ir};
                if (name=="reference") check(r.linear.emplace(label,t).second,"Duplicate linear spin");
                else check(r.circular.emplace(h,t).second,"Duplicate circular spin");
            }
            ++n;
        }
        check(n==(name=="averaged"?21:918),"Incomplete "+path.string());
    }
    return samples;
}

// Analytic eikonal coefficient. The two final charges alone occur for
// neutral beams. For elastic scattering cross the incoming charges.
C soft_pole(const ew_inputs& in,const std::string& key,R e,R z) {
    const R pi=std::acos(-1.L),r=e*e/(4*in.mw*in.mw);
    auto pair=[&](R p) {
        const R eta=std::acosh(std::abs(p));
        return C(eta,p>0?-pi:0)/std::tanh(eta)-1.L;
    };
    const auto same=pair(2*r-1);
    if (key.front()!='W') return in.alpha/(2*pi)*same;
    const auto t=pair(-r+(r-1)*z),u=pair(-r-(r-1)*z);
    return in.alpha/pi*(same+t-u);
}

void compare(R& peak,C computed,C expected,R scale,const std::string& test) {
    const R error=std::abs(computed-expected)/scale;
    if (!(error<2.e-8L)) {
        std::cerr<<test<<" got "<<computed<<" expected "<<expected<<" residual "<<error<<'\n';
        throw std::runtime_error(test);
    }
    peak=std::max(peak,error);
}
}

int main(int argc,char** argv) {
    check(argc==3,"Supply models and checks directories");
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto in=model_ew_inputs(sm);
    const auto all=read(argv[2],in.mz);
    check(all.size()==21,"Missing W pair production points");
    R ward=0,raw=0,soft=0,linear=0,circular=0,mad=0,averaged=0,pole=0;
    std::map<std::string,charged_boson_kernel> prepared;
    for (const auto& [k,r]:all) {
        const auto& process=std::get<0>(k);
        const R e=std::get<1>(k),z=std::get<2>(k);
        const auto axes=charged_boson_axes(process);
        const R spins=axes[0].size()*axes[1].size();
        const auto slots=axes[0].size()*axes[1].size()*9;
        check(r.linear.size()==slots && r.circular.size()==slots && r.fixed.size()==slots,"Missing spins");
        const R norm=r.diagram.born;
        check(norm>0,"Zero Born norm");
#ifdef CHECK_SPINAS_CHARGED_BOSON
        const auto it=prepared.try_emplace(process,sm,process,in).first;
        const charged_boson_project::process client(it->second,e,z,2);
        const auto& point=client.point;
#else
        const auto [it,first]=prepared.try_emplace(process,sm,process,in);
        const auto point=it->second.evaluate(e,z,first?2:1);
        if (first) {
            const auto original=evaluate_charged_boson(sm,process,e,z,in);
            check(point.born.linear==original.born.linear && point.loop.linear==original.loop.linear &&
                  point.soft.linear==original.soft.linear && point.uv==original.uv,"Parallel projections changed");
        }
#endif
        pole=std::max(pole,point.uv);
        if (process[0]=='A') {
            for (int j=0;j<(process[1]=='A'?2:1);++j) {
                std::string s="xxtt";
                s[j]='q';
                if (process[1]=='h') s[1]='h';
                const auto v=test_photon_replacement(sm,process,s,e,z,in);
                raw=std::max(raw,std::abs(v.finite));
                compare(ward,v.born,{},std::sqrt(norm),process+" momentum replacement Born");
                compare(ward,v.ir,{},std::sqrt(norm),process+" momentum replacement IR");
                compare(ward,v.continued,{},std::sqrt(norm),process+" momentum replacement loop");
            }
        }
        const C factor=soft_pole(in,process,e,z);
        auto signed_amp=[&](R& peak,neutral_spin a,neutral_spin b) {
            compare(peak,a.born,b.born,std::sqrt(norm),process+" Born");
            compare(peak,a.loop,b.loop,std::sqrt(norm),process+" virtual");
            compare(peak,a.ir,b.ir,std::sqrt(norm),process+" IR");
            compare(soft,a.ir,factor*a.born,std::sqrt(norm),process+" analytic soft pole");
        };
        for (const auto& [s,t]:r.linear) {
            signed_amp(linear,{point.born.linear.at(s),point.loop.linear.at(s),point.soft.linear.at(s)},t);
        }
        auto check_rate=[&](R& peak,neutral_interference a,neutral_interference b) {
            compare(peak,a.born,b.born,norm,process+" Born square");
            compare(peak,a.interference,b.interference,norm,process+" interference");
            compare(peak,a.ir,b.ir,norm,process+" soft");
        };
        neutral_interference sum{};
        for (const auto& [h,t]:r.circular) {
#ifdef CHECK_SPINAS_CHARGED_BOSON
            const auto v=client.amp(h);
#else
            const auto v=point.helicity(h);
#endif
            signed_amp(circular,v,t);
            const auto u=2.L*std::conj(v.born);
            const neutral_interference rate{std::norm(v.born),u*v.loop,u*v.ir};
            check_rate(mad,rate,r.fixed.at(h));
            sum.born+=rate.born/spins;
            sum.interference+=rate.interference/spins;
            sum.ir+=rate.ir/spins;
        }
        check_rate(averaged,point.average(),r.diagram);
        check_rate(averaged,point.average(),r.madloop);
        check_rate(averaged,sum,r.madloop);
        std::cout<<process<<" at "<<e<<" GeV, Born "<<sum.born<<" interference "<<sum.interference<<std::endl;
    }
    // A requested crossing changes the beam spin average and can change
    // both thresholds. Averaging over three W states gives 4/9 of the
    // corresponding AA result before applying final symmetry factors.
    const auto axes=charged_boson_axes("AW+W+h");
    check(axes==std::array<std::string,4>{"xy","xyL","tyL","h"},"Crossed axes");
    for (const auto key:{"AW+AW-","W+W+ZZ","W-AA","AAZZ","W-WhW+"}) {
        bool bad=false;
        try { charged_boson_axes(key); } catch (const std::invalid_argument&) { bad=true; }
        check(bad,"Accepted invalid charged-boson order");
    }
    const auto control=all.at({"AAW+W-",300,.3L}).madloop;
    const auto inverse=charged_boson_kernel(sm,"W+W-AA",in).evaluate(300,.3L).average();
    compare(averaged,inverse.born,4.L/9*control.born,control.born,"Inverse Born");
    compare(averaged,inverse.ir,4.L/9*control.ir,control.born,"Inverse pole");
    compare(averaged,inverse.interference,4.L/9*control.interference,control.born,"Inverse finite");
    check(pole<1.e-9L,"Uncancelled UV");
    std::cout<<"918 linear and circular amplitudes "<<linear<<" "<<circular
             <<", 918 MadLoop interferences "<<mad<<", 21 averages "<<averaged<<", UV "<<pole<<", analytic soft "<<soft<<", raw photon "<<raw<<", continued "<<ward<<'\n';
}
