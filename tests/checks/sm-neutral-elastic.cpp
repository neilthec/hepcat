#include "sm_neutral_elastic_point.hpp"
#ifdef CHECK_SPINAS_NEUTRAL_ELASTIC
#include "neutral_elastic.hpp"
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
        const auto path=dir/("neutral-elastic-"+group)/(name+".csv");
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
        check(n==(name=="averaged"?6:270),"Incomplete "+path.string());
    }
    return samples;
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
    check(all.size()==6,"Missing ZZ scattering points");
    R linear=0,circular=0,mad=0,averaged=0,pole=0;
#ifdef CHECK_SPINAS_NEUTRAL_ELASTIC
    std::string previous;
    std::unique_ptr<neutral_elastic_project::channel> prepared;
#endif
    for (const auto& [k,r]:all) {
        const auto& process=std::get<0>(k);
        const R e=std::get<1>(k),z=std::get<2>(k);
        const auto slots=process=="ZZZZ"?81u:9u;
        check(r.linear.size()==slots && r.circular.size()==slots && r.fixed.size()==slots,"Missing spins");
        const R norm=r.diagram.born;
        check(norm>0,"Zero Born norm");
#ifdef CHECK_SPINAS_NEUTRAL_ELASTIC
        if (previous!=process) {
            prepared.reset();
            prepared=std::make_unique<neutral_elastic_project::channel>(sm,process);
            previous=process;
        }
        const neutral_elastic_project::process client(*prepared,e,z);
        const auto& point=client.point;
#else
        const auto point=evaluate_neutral_elastic(sm,process,e,z,in);
#endif
        pole=std::max(pole,point.uv);
        auto signed_amp=[&](R& peak,neutral_spin a,neutral_spin b) {
            compare(peak,a.born,b.born,std::sqrt(norm),process+" Born");
            compare(peak,a.loop,b.loop,std::sqrt(norm),process+" virtual");
            compare(peak,a.ir,b.ir,std::sqrt(norm),process+" IR");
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
#ifdef CHECK_SPINAS_NEUTRAL_ELASTIC
            const auto v=client.amp(h);
#else
            const auto v=point.helicity(h);
#endif
            signed_amp(circular,v,t);
            const auto u=2.L*std::conj(v.born);
            const neutral_interference rate{std::norm(v.born),u*v.loop,u*v.ir};
            check_rate(mad,rate,r.fixed.at(h));
            sum.born+=rate.born/9;
            sum.interference+=rate.interference/9.L;
            sum.ir+=rate.ir/9.L;
        }
        check_rate(averaged,point.average(),r.diagram);
        check_rate(averaged,point.average(),r.madloop);
        check_rate(averaged,sum,r.madloop);
        std::cout<<process<<" at "<<e<<" GeV, Born "<<sum.born<<" interference "<<sum.interference<<std::endl;
    }
    check(pole<1.e-9L,"Uncancelled UV");
    std::cout<<"270 linear and circular amplitudes "<<linear<<" "<<circular
             <<", 270 MadLoop interferences "<<mad<<", six averages "<<averaged<<", UV "<<pole<<'\n';
}
