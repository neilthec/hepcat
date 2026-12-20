#include "sm_boson_formula.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace hepcat::sm_loop;
using namespace hepcat::loop_sewing::integral;

int main(int argc,char** argv) try {
    const hepcat::model sm(argc>1?argv[1]:"models",1,"SM",4);
    long double worst=0;
    unsigned checks=0;
    auto check=[&](std::vector<std::string> labels,std::string f,ew_sector s) {
        const boson_formula exact(sm,labels,s,f);
        if(!exact.products()) throw std::runtime_error("No products");
        if(labels.size()==2 && f=="t") {
            const auto x=exact.finite(0);
            if(x.mathematica().find("LoopSimplex")==std::string::npos ||
               x.latex().find("\\Delta")==std::string::npos)
                throw std::runtime_error("Missing scalar simplex");
        }
        for(auto mh:{95.L,125.L}) {
            ew_inputs in;
            in.mh=mh;
            in.masses={173,125,160,133,120,135,155,172,153};
            if(mh==95) {in.scale=55; in.mw=81; in.alpha=.007L;}
            std::vector<boson_end> legs;
            const auto x=momentum(0,1,0,0),y=momentum(0,-1,0,0);
            if(labels.size()==2) legs={{labels[0],momentum(0,0,0,40),x},
                                       {labels[1],momentum(0,0,0,-40),y}};
            else legs={{"h",momentum(-mh,0,0,0),{}},
                       {labels[1],momentum(mh/2,0,0,mh/2),x},
                       {labels[2],momentum(mh/2,0,0,-mh/2),y}};
            const unsigned order=labels.size()==2?50:12;
            const auto old=boson_loops(sm,in).proper(legs,{order,0,1000000,s,f});
            const auto now=exact.evaluate(legs,in,{in.scale,order});
            for(auto p : {std::make_pair(old.loop.uv,now.loop.uv),
                          std::make_pair(old.loop.finite,now.loop.finite)}) {
                const auto err=std::abs(p.first-p.second)/std::max(1.L,std::abs(p.first));
                if(!(err<=5.e-11L)) {
                    std::cerr<<labels.front()<<f<<' '<<p.first<<" vs "<<p.second<<"\n";
                    throw std::runtime_error("Symbolic projection failed");
                }
                ++checks;
                worst=std::max(err,worst);
            }
        }
        std::cout<<labels[0]<<labels[1]<<" "<<f<<" "<<exact.products()<<" products\n"<<std::flush;
    };
    for(auto who:{"t","W+"}) {
        const auto sector=who[0]=='t'?ew_sector::fermions:ew_sector::bosons;
        check({"A.+","A.-"},who,sector);
        check({"h","A.+","A.+"},who,sector);
    }
    check({"h","G.+","G.-"},"t",ew_sector::fermions);
    check({"A.+","Z"},"e",ew_sector::fermions);
    check({"W+","W-"},"",ew_sector::fermions);
    check({"W+","W-"},"",ew_sector::bosons);
    check({"Z","Z"},"",ew_sector::full);
    check({"h","h"},"",ew_sector::full);
    std::cout<<checks<<" symbolic boson coefficients. Largest scaled error "<<worst<<"\n";
} catch(const std::exception& e) {std::cerr<<e.what()<<"\n";return 1;}
