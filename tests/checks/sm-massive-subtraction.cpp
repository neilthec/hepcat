#include "sm_loop_hosts/particle/massive_subtraction.hpp"
#include "sm_open_line.hpp"
#include <iostream>
using namespace hepcat::sm_loop;
using namespace hepcat::sm_loop::massive_ir;

void close_to(long double actual,long double expected,long double tolerance=2.e-11L) {
    if (!(std::abs(actual-expected)<=tolerance*(1+std::abs(expected)))) {
        std::cerr<<actual<<" != "<<expected<<"\n";
        throw std::runtime_error("Infrared subtraction regression");
    }
}

// Independent angular integration for a back-to-back equal-mass pair.
// Set tanh(x) = beta cos(theta), 0 < x < b, b = atanh(beta).
// The soft angular measure is 4 r dx/beta. The logarithm includes
// the finite term from expanding sin(theta)^(-2 epsilon).
long double angular_soft(long double b, long double log_energy, unsigned n) {
    const auto beta=std::tanh(b);
    long double sum=0;
    for (unsigned i=0;i<n;++i) {
        // x=b(1-u^2) smooths the endpoint r log(r).
        const auto u=(i+.5L)/n, dx=b*u*u;
        const auto r=std::sinh(2*b-dx)*std::sinh(dx)/square(std::cosh(b));
        sum+=8*b*u*r/beta*(log_energy+.5L*std::log(r)-std::log(beta*std::cosh(b-dx)));
    }
    return sum/n;
}

int main() {
    for (auto m:{.00216L,4.2L,172.5L}) {
        constexpr long double E=250, cut=10, mu=91.29214308315318L;
        const auto k=std::sqrt((E-m)*(E+m)), b=std::acosh(E/m);
        const auto value=soft(leg(m,k,{0,0,1}),leg(m,k,{0,0,-1}),E*E+k*k,std::log(2*cut/mu));
        const auto log_energy=std::log(cut/mu);
        const auto direct=(4*angular_soft(b,log_energy,65536)-angular_soft(b,log_energy,32768))/3;
        close_to(value.pole,1-2*b/std::tanh(2*b));
        close_to(value.finite,direct);
    }
    // Unequal masses, one ultrarelativistic leg, and unequal velocities.
    for (auto m:{.0005L,.105L,81.L,172.L}) {
        const born_point k({500,91,10,{0,0,m,4.2L},{0,0,-1,1},.0078L,.1L},-.42L);
        host_virtual h;
        h.born=1;
        const emission a(k,h,false);
        const auto ref=integrated_soft_rapidity(k.p[2].rapidity(),k.p[3].rapidity(),10,91);
        close_to(a.sum.pole,ref.single_pole*k.c.alpha/(2*pi));
        close_to(a.sum.finite,ref.finite*k.c.alpha/(2*pi));
        for (auto u:{.000001L,.25L,.999L}) {
            const auto v=a.draw(0,u,1.234L);
            close_to(dot(v,v),1);
            if (!(a.local(v)>0 && a.density(v)>0)) return 1;
            for (auto w:{1.e-9L,.02L,9.99L}) {
                long double p[5][4]{};
                const auto jac=k.recoil(w,v,p);
                if (!(jac>0 && jac<=1.0000000001L)) return 2;
                for (unsigned j=0;j<4;++j)
                    close_to(p[0][j]+p[1][j]-p[2][j]-p[3][j]-p[4][j],0);
                for (unsigned i=0;i<5;++i)
                    close_to(square(p[i][0])-square(p[i][1])-square(p[i][2])-square(p[i][3]),
                             i==4 ? 0.L : square(k.p[i].mass),1.e-10L);
            }
        }
        auto exact=[](const long double p[5][4]) {return 1/square(p[4][0]);};
        const auto sample=a.remainder(16,523,exact);
        if (!std::isfinite(sample) || sample!=a.remainder(16,523,exact) ||
            sample==a.remainder(16,524,exact)) return 3;
    }
    try {
        const born_point bad({500,91,10,{0,0,.1L,.1L},{1,-1,0,0},.0078L,.1L},0);
        host_virtual h;
        h.born=1;
        const emission invalid(bad,h,false);
        return 4;
    } catch (const std::invalid_argument&) {}
}
