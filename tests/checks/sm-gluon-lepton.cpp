#include "sm_gluon_lepton.hpp"
#include "model.hpp"
#ifdef CHECK_GLUON_LEPTON
#include "gluon_lepton.hpp"
#endif
#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
static void require(bool ok,const std::string& msg) {
    if (!ok) throw std::runtime_error(msg);
}
int main(int argc,char** argv) {
    require(argc==3,"Supply models and checks directories");
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto inputs=model_ew_inputs(sm);
    const std::filesystem::path dir(argv[2]);
    std::map<std::pair<std::string,R>,gluon_lepton_result> cache;
    R signed_peak=0,spin_peak=0,avg_peak=0,null_peak=0;
    unsigned count[3]={};
    for (int test=0;test<3;++test) {
        std::ifstream file(dir/(test==0?"gluon-lepton-reference/reference.csv":
            test==1?"gluon-lepton-madloop/helicity.csv":"gluon-lepton-madloop/averaged.csv"));
        std::string line;
        require(bool(std::getline(file,line)),"Missing independent check");
        std::set<std::string> rows;
        while (std::getline(file,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line);
            std::string f;
            R e,c,mu;
            row>>f>>e>>c>>mu;
            require(row && std::abs(mu-inputs.mz)<1e-10L && std::abs(c)<1,"Invalid test input");
            const auto key=std::make_pair(f,e);
            if (!cache.count(key)) {
                gluon_leptons calc(sm,f);
                auto a=calc.evaluate(e),b=calc.evaluate(e,144);
                require(std::abs(a.scalar-b.scalar)+std::abs(a.axial-b.axial)
                    <=2e-12L*(std::abs(a.scalar)+std::abs(a.axial)),"Unstable triangle");
                cache.emplace(key,a);
            }
            const auto& x=cache.at(key);
            std::string tag=f+" "+std::to_string(e);
#ifdef CHECK_GLUON_LEPTON
            const gluon_lepton_project::point sp{x};
#endif
            if (test==0) {
                char i,j;
                int h,k;
                R hr,hi,zr,zi,re,im;
                row>>i>>j>>h>>k>>hr>>hi>>zr>>zi>>re>>im;
                require(row && (i=='x' || i=='y') && (j=='x' || j=='y'),"Malformed signed check");
                tag+=std::string(1,i)+j+std::to_string(h)+std::to_string(k);
                const C H=i==j && h==k?x.scalar*R(h):C{};
                const C Z=i!=j && h==k?(i=='x'?x.axial:-x.axial):C{};
                R diff=std::max({std::abs(H-C(hr,hi)),std::abs(Z-C(zr,zi)),std::abs(H+Z-C(re,im))});
#ifdef CHECK_GLUON_LEPTON
                auto axis=[](char a){return spinas::cvector(a=='x'?1:0,a=='y'?1:0);};
                diff=std::max(diff,std::abs(sp.linear(axis(i),axis(j),h,k)-C(re,im)));
#endif
                const R scale=std::abs(C(hr,hi))+std::abs(C(zr,zi));
                if (scale) signed_peak=std::max(signed_peak,diff/scale);
                require(diff<=3e-12L*scale,"Signed scalar or axial mismatch at "+tag);
            } else {
                R predicted=x.averaged(),ref;
                if (test==1) {
                    int i,j,h,k;
                    row>>i>>j>>h>>k;
                    require(bool(row),"Missing helicities");
                    for (int n:{i,j,h,k}) tag+=std::to_string(n);
                    predicted=8*std::norm(x.helicity({i,j,h,k}));
#ifdef CHECK_GLUON_LEPTON
                    R sum=0;
                    for (unsigned a=0;a<8;++a) for (unsigned b=0;b<8;++b)
                        sum+=std::norm(sp.amp(i,j,h,k,a,b));
                    require(std::abs(sum-predicted)<=2e-13L*predicted,"SPINAS helicity mismatch");
                    predicted=sum;
#endif
                }
                row>>ref;
                require(row && std::isfinite(ref) && std::isfinite(predicted),"Malformed square");
                if (predicted==0) {
                    null_peak=std::max(null_peak,std::abs(ref));
                    require(std::abs(ref)<1e-28L,"Expected a forbidden spin or massless pair at "+tag);
                } else {
                    const R err=std::abs((predicted-ref)/predicted);
                    auto& peak=test==1?spin_peak:avg_peak;
                    peak=std::max(peak,err);
                    require(err<1e-8L,"MadLoop mismatch at "+tag+" fractional error "+std::to_string(err));
                }
            }
            require(rows.insert(tag).second,"Duplicate check at "+tag);
            ++count[test];
        }
    }
    require(cache.size()==18 && count[0]==288 && count[1]==180 && count[2]==18,"Incomplete check");
    const auto pole=gluon_leptons(sm,"e").evaluate(inputs.mz);
    require(std::norm(pole.axial)>0 && std::isfinite(std::norm(pole.axial)),"False Z pole");
    std::cout<<"288 signed checks "<<signed_peak<<", 180 MadLoop helicities "<<spin_peak
             <<", 18 MadLoop averages "<<avg_peak<<", absolute null "<<null_peak<<'\n';
}
