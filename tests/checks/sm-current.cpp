// Four-dimensional spinor checks of the cut and the open emissions.
#include "sm_current.hpp"
#include "model.hpp"
#include "qed_nlo_matrix_internal.hpp"
#include "higgs_triangle.hpp"
#include <iostream>
#include <iomanip>

namespace {
namespace q=hepcat::qed_loop;
using q::real;
using q::momentum;
void close(real a,real b,real tol=5e-13L) {
    if (!(std::abs(a-b)<=tol*std::max(1.L,std::abs(b)))) {
        std::cerr<<std::setprecision(18)<<a<<" vs "<<b<<'\n';
        throw std::runtime_error("Massless current mismatch");
    }
}
real trace(std::initializer_list<momentum> order) {
    q::value t{};
    for (unsigned i=0;i<2;++i) for (unsigned j=0;j<2;++j) {
        q::wave_pair u{};
        u[i][j]=1;
        for (const auto& k:order) u=q::insert(k,u);
        t+=u[i][j];
    }
    close(t.imag(),0);
    return t.real();
}
void cut(real x) {
    const momentum p{.5,0,0,.5},r{.5,0,0,-.5},k{.5,std::sqrt(x*(1-x)),0,.5L-x};
    const auto t=q::difference(momentum{1,0,0,0},k);
    real born=0,product=0;
    for (unsigned i=0;i<4;++i) {
        const auto a=q::axis(i);
        born-=q::metric(i)*trace({p,a,r,a});
        for (unsigned j=0;j<4;++j) {
            const auto b=q::axis(j);
            product-=q::metric(i)*q::metric(j)*trace({p,b,k,a,t,b,r,a});
        }
    }
    close(born,4);
    close(product/(born*x),2*(1-x)*(1-x)/x);
}
void radiation(real x1,real x2) {
    const real c=1-2*(x1+x2-1)/(x1*x2);
    const momentum total{1,0,0,0}, p{x1/2,0,0,x1/2},
        r{x2/2,x2*std::sqrt(1-c*c)/2,0,x2*c/2};
    const auto pk=q::difference(total,r),rk=q::difference(total,p);
    const auto k=q::difference(pk,p);
    const real u=1-x2,v=1-x1;
    real square=0,ward=0;
    for (unsigned i=1;i<4;++i) {
        const auto a=q::axis(i);
        const auto spin=[&](const momentum& b) {
            return trace({p,b,pk,a,r,a,pk,b})/(u*u)+trace({p,a,rk,b,r,b,rk,a})/(v*v)
                   -2*trace({p,b,pk,a,r,b,rk,a})/(u*v);
        };
        for (unsigned j=0;j<4;++j) square-=q::metric(j)*spin(q::axis(j));
        ward+=spin(k);
    }
    close(ward,0,1.e-10L);
    close(square/8,(x1*x1+x2*x2)/(u*v));
    const auto rate=[&](int piece,double cut) {
        return hepcat_current_real(x1,x2,1,1,.118,cut,piece)/(8*q::pi*.118L*(4.L/3));
    };
    close(rate(1,0),square/8);
    close(rate(0,0),hepcat::sm_loop::subtracted_current(x1,x2));
    for (const double cut:{.01,.1,.25}) close(rate(1,cut)+rate(2,cut),rate(0,0));
    const real d1=(2/(u+v)-1-x1)/u+v/x2;
    const real d2=(2/(u+v)-1-x2)/v+u/x1;
    close(square/8-d1-d2,hepcat::sm_loop::subtracted_current(x1,x2),2.e-10L);
}
}
int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply the models directory");
    using namespace hepcat::sm_loop;
    const hepcat::model sm(argv[1],1,"SM",3);
    for (real x:{.01L,.12L,.3L,.5L,.76L,.95L}) {
        cut(x);
        radiation(1-x/2,.5L+x/2);
        radiation(.7L,.99L-x/3);
    }
    // Use x1 <= x2 and reflect. Split at x1 = 1/2 for regular limits.
    real finite=0;
    for (int half:{0,1}) detail::quadrature(32,[&](real t,real u) {
        const real x=(t+half)/2,y0=std::max(x,1-x);
        detail::quadrature(32,[&](real z,real v) {
            finite+=u*v*(1-y0)*subtracted_current(x,y0+z*(1-y0));
        });
    });
    close(finite,-.5);
    // The resolved region is a smaller triangle in the Dalitz plane.
    // The independent one-dimensional check integrates x2 analytically.
    for (real y:{.05L,.1L,.2L}) {
        real resolved=0,exact=0;
        detail::quadrature(64,[&](real t,real weight) {
            const real x=2*y+t*(1-3*y);
            exact+=weight*(1-3*y)*2*x*x/(1-x)*std::log((x-y)/y);
            detail::quadrature(64,[&](real z,real w) {
                const real x2=1-x+y+(x-2*y)*z;
                resolved+=weight*(1-3*y)*w*(x-2*y)*
                    hepcat_current_real(x,x2,1,1,.118,y,1)/(8*q::pi*.118L*(4.L/3));
            });
        });
        close(resolved,exact);
        std::cout<<std::setprecision(15)<<"Resolved integral for cut "<<y<<": "<<exact<<'\n';
    }
    if (!std::isnan(hepcat_current_real(.2,.3,1,1,.118,0,0)) ||
        !std::isnan(hepcat_current_real(.6,.8,1,1,.118,0,2)))
        throw std::runtime_error("Invalid Dalitz point or veto accepted");
    const real z=91.188L,w=80.41900244575616L,alpha=1/132.507L,strong=.118L;
    for (auto pair:{"uu","dd","cc","ss","du","sc"}) {
        const real m=pair[0]==pair[1] ? z : w;
        for (auto scale:{.5L,1.L,2.L}) {
            const auto a=quark_current(sm,{pair[0]},{pair[1]},{scale*m,alpha,strong,z,w});
            const real born=pair[0]!=pair[1] ? 2759.646811359315L :
                (*pair=='u'||*pair=='c') ? 1329.7846306208805L : 1705.278404739989L;
            close(a.born,born);
            const auto& t=a.interference;
            close(t.double_pole,-2);
            close(t.single_pole,-3-4*std::log(scale));
            close(t.finite,q::pi*q::pi-8-6*std::log(scale)-4*std::pow(std::log(scale),2));
            close(t.double_pole+a.integrated_dipoles.double_pole,0);
            close(t.single_pole+a.integrated_dipoles.single_pole,0);
            close(a.width,a.born*(1+strong/q::pi)/(16*q::pi*m));
        }
    }
    std::cout<<"Passed 6 two-particle cuts, 12 gluon spin and Ward checks, "
             <<"real integral "<<double(finite)<<" and 18 scale comparisons.\n";
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n'; return 1;
}
