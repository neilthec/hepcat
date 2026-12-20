#include "sm_gluon_box.hpp"
#include "loop_integral.hpp"
#include "validation_numeric.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
using V=box_spinors::spinor;
using D=std::array<C,4>;
using event=std::array<box_spinors,4>;
const R pi=std::acos(-1.L);
unsigned count=0;
R worst=0;

void check(const char* title,C actual,C expected,R tol=2.e-11L) {
    const R scale=expected==C{}?1.L:std::abs(expected);
    const R delta=std::abs(actual-expected)/scale;
    if (!(delta<tol)) {
        std::cerr<<title<<" got "<<actual<<" expected "<<expected<<" error "<<delta<<"\n";
        throw std::runtime_error("Gluon box test failed");
    }
    worst=std::max(worst,delta);
    ++count;
}

C wedge(const V& x,const V& y) { return x[0]*y[1]-x[1]*y[0]; }
C det(const D& p) { return p[0]*p[3]-p[1]*p[2]; }
D momentum(const box_spinors& p) {
    const auto& a=p.angle;
    const auto& b=p.square;
    return {a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]};
}
D shift(D p,const box_spinors& k,R sign=-1) {
    const auto q=momentum(k);
    for (unsigned i=0;i<4;++i) p[i]+=sign*q[i];
    return p;
}

// Direct, unreduced three-point amplitude for a complex cut scalar.
// Evaluate each corner with its own reference, without pairing the insertions.
C corner(D l,const box_spinors& p,V q,int h) {
    if (h<0) std::swap(l[1],l[2]);
    const auto& x=h>0?p.angle:p.square;
    const auto& v=h>0?p.square:p.angle;
    V inserted{l[0]*v[1]-l[1]*v[0],l[2]*v[1]-l[3]*v[0]};
    return wedge(q,inserted)/wedge(q,x);
}

// Compile the exported FullForm, including its spinor chains and i/Pi^2.
C eval(const amp_expression& expression,const event& e,C mu2) {
    Algebra a;
    validation::point p;
    for (const auto& leg:e) {
        p.angles.push_back(leg.angle);
        p.squares.push_back(leg.square);
        p.masses.push_back(0);
    }
    return validation::expression_evaluator(a,a.parse(expression.str()),{{"muPerp2",mu2}})(p);
}

// Independent four-leg specialization of hep-th/0506068 Eq. (3.4).
// This uses the other two adjacent brackets after cancellation.
C cyclic_trace(const event& e,int h) {
    auto angle=[&](int i,int j) {
        return h>0?-wedge(e[i].angle,e[j].angle):wedge(e[i].square,e[j].square);
    };
    auto square=[&](int i,int j) {
        return h>0?wedge(e[i].square,e[j].square):-wedge(e[i].angle,e[j].angle);
    };
    C trace=angle(0,1)*square(1,2)*angle(2,3)*square(3,0);
    for (unsigned i=0;i<4;++i) trace/=angle(i,(i+1)%4);
    return C(0,-1)*trace/(48*pi*pi);
}

void verify_cut(const gluon_box_formula& f,const event& e,D start,int h) {
    const C mu2=det(start);
    D l=start;
    C product=1;
    for (unsigned i=0;i<4;++i) {
        const auto& p=e[i];
        check("null external",det(momentum(p)),0);
        const V q{C(2,-.3L*i),C(-.9L,i+.4L)},r{C(.3L,.1L),C(1,.2L*i)};
        const C x=corner(l,p,q,h);
        check("change reference",corner(l,p,r,h),x);
        l=shift(l,p);
        check("internal cut",det(l),mu2);
        check("use other side",corner(l,p,r,h),x);
        product*=x;
        if (i==1) check("first adjacent contraction",eval(f.adjacent,e,mu2),product);
    }
    for (unsigned k=0;k<4;++k) check("closure",l[k]-start[k],0);
    check("quadruple cut",eval(f.cut,e,mu2),product);
    const C primitive=cyclic_trace(e,h);
    check("shifted integral",C(0,-1)*product/(48*pi*pi*mu2*mu2),primitive);
    check("finite export",eval(f.finite,e,mu2),primitive);
    check("finite numerical",same_helicity_box_amplitude(e,h),primitive);
}

void complex_cuts(const gluon_box_formula& f,int h) {
    // Columns 1,2 in an angle basis, columns 3,4 in a square basis.
    // The complementary columns solve momentum conservation exactly.
    for (int k=1;k<=6;++k) {
        const C a(1,k*.11L),b(.3L,-.9L),c(-.4L,.07L*k),d(1.2L,.19L);
        event e{{{{1,0},{-a,-c}},{{0,1},{-b,-d}},{{a,b},{1,0}},{{c,d},{0,1}}}};
        for (unsigned i=0;i<4;++i) {
            // Non-unit complex little-group weights expose phase mistakes.
            const C t(.8L+i*.1L,k*.04L);
            for (auto& v:e[i].angle) v*=t;
            for (auto& v:e[i].square) v/=t;
        }
        for (C x:{C(1,.1L),C(.2L,1.5L),C(-.7L,.4L)}) {
            // L lies between legs 1 and 2. Its first row is parallel to
            // square 2 and its second to square 1. The next cut fixes y.
            const C y=d*(x*b-a)/(a*c);
            D l{x*b,x*d,y*a,y*c};
            verify_cut(f,e,shift(l,e[0],1),h);
        }
    }
}

void real_section(const gluon_box_formula& f,int h) {
    const R norm=same_helicity_box_squared(h);
    check("normalization",norm,1/std::pow(48*pi*pi,2));
    for (unsigned seed=1;seed<=16;++seed) {
        const auto p=validation::sample_point({0,0,0,0},seed);
        event e;
        for (unsigned i=0;i<4;++i) e[i]={p.angles[i],p.squares[i]};
        const auto result=same_helicity_box_amplitude(e,h);
        check("physical norm",std::norm(result),norm);
        check("physical formula",eval(f.finite,e,1),result);
        check("parity",same_helicity_box_amplitude(e,-h),-std::conj(result));
        std::rotate(e.begin(),e.begin()+1,e.end());
        check("cyclic order",same_helicity_box_amplitude(e,h),result);
    }
}

void dimension_shift() {
    // Independent radial reduction and simplex quadrature. The shifted
    // UV residue is independent of the external scales. Use distinct
    // spacelike shifts to avoid singular endpoints of a generic box.
    namespace m=loop_sewing::integral;
    const auto t=m::polynomial::variable(4);
    for (R scale:{.25L,2.L,17.L}) {
        const std::vector<m::link> links{
            {m::momentum(0,0,0,0),0},{m::momentum(0,scale,0,0),0},
            {m::momentum(0,0,scale,0),0},{m::momentum(0,0,0,scale),0}};
        const auto r=m::moment_integral(links,t*t*t*t,{1,5}).evaluate();
        check("no pole",r.uv,0);
        check("shifted volume",r.finite,-1.L/6);
    }
}

} // namespace

int main() try {
    dimension_shift();
    for (int h:{1,-1}) {
        const auto f=same_helicity_box(h);
        if (f.finite.mathematica(false).find("SpinorChain")==std::string::npos ||
            f.finite.latex().find("muPerp2")!=std::string::npos ||
            f.finite.latex().find("langle")==std::string::npos)
            throw std::runtime_error("Incomplete symbolic box export");
        complex_cuts(f,h);
        real_section(f,h);
    }
    try { same_helicity_box(0);throw std::runtime_error("Accepted invalid helicity"); }
    catch (const std::invalid_argument&) { ++count; }
    try { same_helicity_box_amplitude({});throw std::runtime_error("Accepted singular kinematics"); }
    catch (const std::domain_error&) { ++count; }
    std::cout<<count<<" dimension-shifted box checks, max scaled error "<<worst<<"\n";
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<"\n";
    return 1;
}
