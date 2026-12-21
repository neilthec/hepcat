// Tests for the finite scalar triangle. No external libraries at runtime.
#include "sm_triangle.hpp"
#include "loop_integral.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using R=long double;
using C=std::complex<R>;
using point=std::array<R,6>;
using hepcat::sm_loop::finite_triangle;
using hepcat::sm_loop::finite_triangle_moments;
const R pi=std::acos(-1.L);
unsigned count=0;
R maximum=0;

void compare(const point& x,C expected,R tolerance=5.e-13L) {
    const auto [p,s,q,u,v,w]=x;
    const C actual=finite_triangle(p,s,q,u,v,w);
    const auto tensor=finite_triangle_moments(p,s,q,u,v,w);
    const R error=std::max(std::abs(actual-expected),std::abs(tensor[0]-expected))/std::abs(expected);
    if (!(error<tolerance)) {
        std::cerr<<std::setprecision(17)<<"C0";
        for (R k:x) std::cerr<<' '<<k;
        std::cerr<<" gives "<<actual<<", expected "<<expected<<'\n';
        throw std::runtime_error("Triangle mismatch");
    }
    ++count;
    maximum=std::max(error,maximum);
}

void permute(const point& x,C expected,R tol=5.e-13L) {
    const auto [p,s,q,u,v,w]=x;
    compare(x,expected,tol);
    compare({q,s,p,u,w,v},expected,tol);
    compare({s,p,q,w,v,u},expected,tol);
    compare({s,q,p,v,w,u},expected,tol);
    compare({q,p,s,w,u,v},expected,tol);
    compare({p,q,s,v,u,w},expected,tol);
}

// Direct simplex integration, for strictly positive polynomials only.
// There is no branch splitting or analytic parameter integration here.
C simplex(const point& x,unsigned index=0) {
    const auto [p,s,q,u,v,w]=x;
    const auto rule=hepcat::loop_sewing::integral::unit_rule(48);
    R sum=0,loss=0;
    for (auto [a,i]:rule) for (auto [t,j]:rule) {
        const R b=(1-a)*t,c=(1-a)*(1-t);
        const R delta=a*u+b*v+c*w-a*b*p-b*c*s-c*a*q;
        if (!(delta>0)) throw std::logic_error("Not below threshold");
        const R moments[]={1,b,c,b*b,b*c,c*c};
        const R term=i*j*(1-a)*moments[index]/delta-loss;
        const R next=sum+term;
        loss=(next-sum)-term;
        sum=next;
    }
    return -sum;
}

C equal(R s) {
    if (!s) return -.5L;
    if (s<=4) {
        const R a=std::atan2(std::sqrt(s),std::sqrt(4-s));
        return -2*a*a/s;
    }
    const R beta=std::sqrt((s-4)/s);
    const C log(2*std::atanh(beta),-pi);
    return log*log/(2*s);
}
} // namespace

int main() try {
    for (R s:{0.L,1.L,3.99L,4.L-1.e-14L,4.L,4.L+1.e-14L,4.01L,9.L}) {
        permute({0,s,0,1,1,1},equal(s));
        const R f=std::scalbn(1.L,30);
        compare({0,s*f,0,f,f,f},equal(s)/f);
    }
    // One massless line and a coincident external shell, still finite.
    for (R m:{1.L,6467.215561L})
        permute({0,m,0,m,0,m},-pi*pi/(6*m));
    for (const point& x:{point{1,2,3,3,7,11},{-2,-5,-9,4,2,1},{1,-5,0,1,3,2},
                        {0,0,0,1,2,3},{2,0,2,4,5,4}})
        permute(x,simplex(x));

    // All six moments remain regular when the two external dyads
    // coincide or when p² q² = (p,q)². Vary both sides of that limit.
    for (const point& x:{point{0,0,0,1,1,1},{0,0,0,1,2,3},{2,0,2,4,5,4},
                         {1,9,4,8,3,5},{1,9+1.e-11L,4,8,3,5},{1,9-1.e-11L,4,8,3,5},
                         {-2,-5,-9,4,2,1},{4,1,1,7,8,9},{1,-5,0,1,3,2}}) {
        const auto [p,s,q,u,v,w]=x;
        const auto direct=finite_triangle_moments(p,s,q,u,v,w);
        for (unsigned j=0;j<direct.size();++j)
            if (!(std::abs(direct[j]-simplex(x,j))<2.e-13L))
                throw std::runtime_error("Weighted triangle differs from direct simplex integration");
    }

    // Independent OneLOop-3.4 calls. See Documentation/Source/SM-triangle.md
    // for the argument convention and the zero-momentum exception.
    constexpr R b=4.7L*4.7L,t=173.L*173.L,z=91.188L*91.188L,w=80.419L*80.419L;
    constexpr R tau=1.777L*1.777L,h=125.L*125.L;
    permute({b,z,b,z,b,b},{-1.03250964560723803e-4L,-2.61257658332155211e-4L},3.e-12L);
    permute({b,z,b,b,z,h},-9.11479724431879182e-5L);
    permute({b,z,b,t,w,w},-4.51523584250026336e-5L);
    permute({b,z,b,w,t,t},-2.52517394250853354e-5L);
    permute({0,z,0,w,0,0},{-9.68526716242264354e-5L,-3.12334824478384811e-4L});
    permute({tau,w,0,z,tau,0},{-1.25443796862177546e-4L,-2.79418087943290210e-4L});
    permute({t,w,b,b,w,z},{-6.11421881271644458e-5L,-1.56202232522391376e-4L});
    permute({-1,-2,-3,0,0,0},-1.25413866741143720L);
    // Permuting the barycentric weights on an open cut also checks
    // the sign of the absorptive part of the vector and tensor terms.
    const auto first=finite_triangle_moments(t,w,b,b,w,z);
    const auto rotated=finite_triangle_moments(w,b,t,w,z,b);
    for (C difference:{rotated[1]-first[2],rotated[2]+first[1]+first[2]-first[0],
                       rotated[3]-first[5],rotated[4]-first[2]+first[4]+first[5],
                       rotated[5]-first[0]+2.L*(first[1]+first[2]-first[4])-first[3]-first[5]})
        if (!(std::abs(difference)<5.e-15L)) throw std::runtime_error("Rotated triangle moment");
    unsigned rejected=0;
    for (const auto& x:{point{0,z,0,0,0,0},{b,z,b,0,b,b},{t,w,b,t,0,w},{z,b,t,t,b,0},
                        {1,1,1,-1,1,1},{0,1,0,1,1,std::numeric_limits<R>::infinity()}}) {
        try { (void)finite_triangle(x[0],x[1],x[2],x[3],x[4],x[5]); }
        catch (const std::domain_error&) { ++rejected; }
        catch (const std::invalid_argument&) { ++rejected; }
    }
    if (rejected!=6) throw std::runtime_error("An invalid or divergent triangle was evaluated");
    std::cout<<count<<" finite triangle comparisons, maximum relative difference "
             <<maximum<<", "<<rejected<<" singular or invalid inputs rejected\n";
    return 0;
} catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
