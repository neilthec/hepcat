// Compare the fast real tree, spin sums and each physical helicity.
// Feed the CSV from points.py on stdin, for one reaction and seed.
// c++ -std=c++17 -O3 -Icsource fixed.cpp -Lbuild -lhepcat_qed_nlo -o fixed
#include "qed_nlo_matrix.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <ctime>

using namespace hepcat::qed_nlo;
int main(int argc, char** argv) {
    if(argc!=3) throw std::invalid_argument("Usage: fixed MODELS {virtual|real} < points.csv");
    matrix m(argv[1]);
    const bool real=std::string(argv[2])=="real";
    std::string line;
    std::cout<<std::setprecision(17);
    while (std::getline(std::cin,line)) {
        if(line.empty()||line.rfind("process,",0)==0) continue;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream in(line);
        std::string legs;
        double roots;
        int seed;
        event p{};
        in>>legs>>seed>>roots;
        if(!in || legs.size()+real>p.size()) throw std::runtime_error("Invalid process");
        for(unsigned i=0;i<legs.size()+real;i++) for(auto& x:p[i])
            if(!(in>>x)) throw std::runtime_error("Missing momentum");
        auto out=[&](int h,weight w) {
            std::cout<<legs<<','<<seed<<','<<h<<','<<w.born<<','<<w.finite<<','<<w.pole<<'\n';
        };
        if(real) { out(-2,{m.real(legs+"a",p),0,0}); continue; }
        auto start=std::clock();
        auto v=m.helicities(legs,p);
        weight sum{};
        for(unsigned i=0;i<v.size();i++){
            out(i,v[i]);
            sum.born+=v[i].born/4;
            sum.finite+=v[i].finite/4;
            sum.pole+=v[i].pole/4;
        }
        out(-1,sum);
        std::cerr<<legs<<' '<<seed<<" helicities CPU "<<double(std::clock()-start)/CLOCKS_PER_SEC<<'\n';
        auto w=m.evaluate(legs,p);
        out(-3,w);
        double scale=std::max({sum.born,std::abs(sum.finite),std::abs(sum.pole)});
        if(std::max({std::abs(w.born-sum.born),std::abs(m.born(legs,p)-sum.born),
                     std::abs(w.finite-sum.finite),std::abs(w.pole-sum.pole)})>1e-8*scale)
            throw std::runtime_error("Physical and orthonormal sums disagree");
        std::cout.flush();
    }
}
