// From the HEPCAT root:
// cmake -S csource -B tests/results/loop-build -DCMAKE_BUILD_TYPE=Release
// cmake --build tests/results/loop-build --target hepcat-qed-loop -j2
// tests/results/loop-build/hepcat-qed-loop models
// All invariants in m^2. The example sets e^2/(16 pi^2) = 1 to print
// loop coefficients without their common factor, not a physical charge.
#include "qed_loop.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
using namespace hepcat::qed_loop;

// Compare all three coefficients, including their imaginary parts.
real difference(const coefficients& a,const coefficients& b) {
    return std::max({std::abs(a.A-b.A),std::abs(a.B-b.B),std::abs(a.Pi-b.Pi)});
}

int main(int argc, char** argv) try {
    const auto folder=argc>1?argv[1]:"models";
    const hepcat::model vertices(folder,3,"QED",3), trees(folder,4,"QED",4);
    const parameters p{1,4*std::acos(-1.L),0.25L,8,1};
    const two_point loop(vertices,trees,p);
    std::cout<<std::setprecision(10)
             <<"One massive charged species. Coefficients in units e^2/(16 pi^2)\n"
             <<"m = 1, lambda = 1/4, M = 8, mu = 1\n"
             <<"Renormalized upper boundary values (real, imaginary)\n";
    real bare=0, renormalized=0, pole=0, pv=0, ct=0, discontinuity=0, scheme=0;
    for(real s : {-8.L,-1.L,0.L,1.L,1.5625L,2.L,4.L,5.L,9.L}) {
        std::cout<<"\ns/m^2 = "<<s<<'\n';
        result first{};
        for(auto method:{method::sewing,method::dispersion}) {
            auto answer=loop.evaluate(s,method);
            const auto& d=answer.dimensional;
            const auto cdr=loop.evaluate(s,method,spin_scheme::conventional).dimensional;
            scheme=std::max(scheme,difference(d.on_shell,cdr.on_shell));
            if(method==method::sewing) first=answer;
            else {
                const auto& a=first.dimensional;
                bare=std::max(bare,difference(a.finite,d.finite));
                pole=std::max(pole,difference(a.pole,d.pole));
                renormalized=std::max(renormalized,difference(a.on_shell,d.on_shell));
                pv=std::max({pv,difference(first.regulated,answer.regulated),
                             difference(first.pv_subtracted,answer.pv_subtracted)});
                ct=std::max({ct,std::abs(a.mass_shift_finite-d.mass_shift_finite),
                    std::abs(a.delta2_finite-d.delta2_finite),std::abs(a.delta3_finite-d.delta3_finite),
                    std::abs(first.mass_shift-answer.mass_shift),std::abs(first.delta2-answer.delta2),
                    std::abs(first.delta3-answer.delta3)});
                const auto cut=loop.cut(s);
                const real pi=std::acos(-1.L);
                discontinuity=std::max(discontinuity,difference(cut,
                  {a.finite.A.imag()/pi,a.finite.B.imag()/pi,a.finite.Pi.imag()/pi}));
            }
            std::cout<<(method==method::sewing?"  spinor sewing  ":"  tree dispersion")
                     <<"  A_R "<<d.on_shell.A<<"  B_R "<<d.on_shell.B<<"  Pi_R "<<d.on_shell.Pi<<'\n';
            if(s==1) {
                std::cout<<"    Dimensional reduction (pole, finite)\n"
                         <<"    dm/m ("<<d.mass_shift_pole<<", "<<d.mass_shift_finite<<")"
                         <<"  d2 ("<<d.delta2_pole<<", "<<d.delta2_finite<<")"
                         <<"  d3 ("<<d.delta3_pole<<", "<<d.delta3_finite<<")\n"
                         <<"    Conventional dimensional regularization (finite)\n"
                         <<"    dm/m "<<cdr.mass_shift_finite<<"  d2 "<<cdr.delta2_finite
                         <<"  d3 "<<cdr.delta3_finite<<'\n'
                         <<"    Finite Pauli-Villars regulator: dm/m "<<answer.mass_shift
                         <<"  d2 "<<answer.delta2<<"  d3 "<<answer.delta3<<'\n';
            }
        }
    }
    std::cout<<std::scientific<<"\nMaximum absolute differences on this grid\n"
             <<"  Dimensional poles          "<<pole<<"\n  Finite coefficients        "<<bare
             <<"\n  On-shell subtracted        "<<renormalized
             <<"\n  DRED vs. CDR on shell      "<<scheme
             <<"\n  Counterterms               "<<ct
             <<"\n  Pauli-Villars coefficients "<<pv
             <<"\n  Imaginary parts / pi       "<<discontinuity<<"\n";
    std::cout<<"\nHeavy regulator removal at s/m^2 = -1, finite PV vs. dimensional reduction\n";
    for(real M:{8.L,32.L,128.L,512.L}) {
        auto par=p;
        par.pv_mass=M;
        auto a=two_point(vertices,trees,par).evaluate(-1,method::sewing);
        std::cout<<"  M/m = "<<M<<"  max absolute difference = "
                 <<difference(a.pv_subtracted,a.dimensional.on_shell)<<'\n';
    }
    return std::max({bare,pole,renormalized,ct,pv,discontinuity,scheme})<1.e-8L?0:1;
} catch(const std::exception& e) {
    std::cerr<<"QED one-loop calculation failed: "<<e.what()<<'\n';
    return 1;
}
