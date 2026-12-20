// Exercise both live COLLIER bridges in one executable, in both orders.
#include "sm_pair_integrals.hpp"
#include "sm_scalar_master.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc,char** argv) try {
    using namespace hepcat::sm_loop;
    if(argc!=2) throw std::invalid_argument("Choose pair or qed");
    auto a=[](){return collier_scalar_master({0,0,10000},173.L*173);};
    auto b=[](){return pair_integrals({0,0,10000},{173.L*173,173.L*173,173.L*173},91.188L).scalar;};
    const auto first=std::string(argv[1])=="pair"?b().finite:a();
    const auto mixed=pair_integrals({0,0,0,0,40000,-25000},{0,0,0,0},320);
    if(std::abs(mixed.scalar.double_pole)<1.e-11L) throw std::runtime_error("Missing infrared pole");
    auto second=a();
    auto third=b().finite;
    if(!(std::abs(first-second)<1.e-16L && std::abs(first-third)<1.e-16L &&
         std::abs(first)>1.e-6L)) throw std::runtime_error("Integral changed between calls");
    std::cout<<"First "<<argv[1]<<" then both bridges, common C0 "<<first<<'\n';
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
