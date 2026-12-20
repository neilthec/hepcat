#include "sm_three_jet.hpp"
#include "reduce.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
const R pi=std::acos(-1.L);

struct symbol {
    Algebra* a;
    Id id;
    symbol operator-() const { return {a,a->mul({a->integer(-1),id})}; }
    symbol operator+(symbol b) const { return {a,a->add({id,b.id})}; }
    symbol operator-(symbol b) const { return *this+(-b); }
    symbol operator*(symbol b) const { return {a,a->mul({id,b.id})}; }
    symbol operator/(symbol b) const { return {a,a->mul({id,a->pow(b.id,-1)})}; }
};

template<class T> struct coefficients {
    T q2,x,y,z; // s45, s12/s45, s13/s45, s23/s45
    T nc,half;
    T log12,log13,log23,log45; // log(mu^2/(-s-i0))
    T box_xy,box_xz,box_yz;
    T l0z,l1z,l0iz,l1iz,l0ix,l1ix;
    T axial_difference;
};

template<class T> struct projection { T tree, open, axial; };

// Bern, Dixon and Kosower, hep-ph/9708239, Appendix IV. Combine the
// cut and scalar terms before the spin sum. Their IV.1 uses order
// (1,3,2,4,5) in our labels and IV.6 has the opposite tree sign.
// Spinor conjugation exchanges chiralities, not the loop's +i0.
template<class T,class Bracket>
projection<T> primitive(const coefficients<T>& c,Bracket bracket) {
    auto a=[&](int i,int j){ return bracket(i,j,true); };
    auto b=[&](int i,int j){ return bracket(i,j,false); };
    const T one=c.half+c.half, two=one+one, three=two+one;
    const T q=c.q2, s12=c.x*q, s23=c.z*q, n=c.nc;
    const T h=a(1,3), k=a(2,3), d=a(4,5), u=a(1,4), v=a(2,4);
    const T tree=v*v/(h*k*d);
    const T chain=a(2,1)*b(1,5)*a(5,4)/q;
    const T leading=-tree*c.box_yz+(v*c.l0z-c.half*chain*c.l1z)*chain/(h*k*d);

    const T p=a(4,1)*b(1,3)/s23, t=a(2,1)*b(1,3)/s12;
    const T subleading=tree*c.box_xy
        +(v*(a(1,2)*a(3,4)-u*k)/k+u*u*k/h)*c.box_xz/(h*h*d)
        +two*b(1,3)*u*v*c.l0z/(h*d*q)
        -c.half*p*p*k*c.l1iz/(h*d)
        +u*u*k*b(3,1)*c.l0iz/(h*h*d*s23)
        -t*a(4,3)*b(3,5)*c.l1ix/(h*s12)
        -t*a(3,4)*u*c.l0ix/(h*h*d)
        -c.half*b(3,5)*(b(1,3)*b(2,5)+b(2,3)*b(1,5))/(b(1,2)*b(2,3)*h*b(4,5));

    // Expand the timelike powers through epsilon^0. The FDH to HV
    // conversion with the renormalized strong coupling leaves -C_F.
    const T vl=-c.half*(c.log13*c.log13+c.log23*c.log23+three*c.log23)-three;
    const T vs=-c.half*(c.log12*c.log12+three*c.log45+one)-three;
    const T cf=c.half*(n-one/n);
    const T open=n*leading+subleading/n+(n*vl-vs/n-cf)*tree;
    const T axial=-b(5,3)*b(3,1)*v*c.axial_difference/(q*q);
    return {tree,open,axial};
}

R l0(R x) { return x==1?-1:std::log(x)/(1-x); }
R l1(R x) {
    const R u=1-x;
    if (std::abs(u)>.01L) return (l0(x)+1)/u;
    R value=0;
    for (int i=12;i>=2;--i) value=u*value-1.L/i;
    return value;
}

R dilog(R x) {
    if (x==0) return 0;
    if (x==1) return pi*pi/6;
    if (x>.5L) return pi*pi/6-std::log(x)*std::log1p(-x)-dilog(1-x);
    R sum=0,term=x;
    for (int k=1;k<=96;++k) {
        sum+=term/(k*k);
        term*=x;
        if (term<std::numeric_limits<R>::epsilon()*sum) break;
    }
    return sum;
}
R box(R x,R y) {
    return dilog(1-x)+dilog(1-y)+std::log(x)*std::log(y)-pi*pi/6;
}

// Twice Q^2 f(m;0,s12,Q^2) from BDK (II.14). With u the simplex
// coordinate shared by the two invariants, integrate the other
// coordinate first. The logarithmic moments have weights 1 and 1/u.
C axial_triangle(R x,R q2,R mass) {
    if (mass==0) return l1(x);
    const R r=q2/(mass*mass);
    // For a heavy doublet the logarithmic moments nearly cancel.
    // Integrate each power of the denominator expansion exactly.
    if (r<=2) {
        R total=0,weight=r/12,poly=1,power=1;
        for (int i=0;i<128;++i) {
            total+=weight*poly;
            if (weight*poly<std::numeric_limits<R>::epsilon()*total) break;
            weight*=r*(i+1)*(i+2)/((2*i+5)*(2*i+6));
            power*=x;
            poly+=(i+2)*power;
        }
        return total;
    }
    auto moments=[](R z) {
        const C angle=z<=4?C(std::asin(std::sqrt(z)/2)):C(pi/2,std::acosh(std::sqrt(z)/2));
        const C root=z<=4?C(std::sqrt(4/z-1)):C(0,-std::sqrt(1-4/z));
        return std::array<C,2>{2.L*root*angle-2.L,-2.L*angle*angle};
    };
    const auto a=moments(r*x), b=moments(r);
    const R u=1-x;
    return (u+(a[0]-b[0])-2.L*(a[1]-b[1])/r)/(u*u);
}

void check(bool ok,const char* reason) {
    if (!ok) throw std::invalid_argument(reason);
}

coefficients<C> numeric(R s12,R s13,R s23,R mu,R n,C axial) {
    const R q=s12+s13+s23,x=s12/q,y=s13/q,z=s23/q;
    check(s12>0 && s13>0 && s23>0 && x<1 && y<1 && z<1 && std::isfinite(q),
          "Expected interior decay invariants");
    check(mu>0 && std::isfinite(mu) && n>=2,"Invalid scale or number of colors");
    auto log=[&](R s){return C(2*std::log(mu)-std::log(s),pi);};
    return {q,x,y,z,n,.5L,log(s12),log(s13),log(s23),log(q),
        box(x,y),box(x,z),box(y,z),l0(z),l1(z),l0(1/z),l1(1/z),l0(1/x),l1(1/x),axial};
}

struct spin_sum { R born{}, open{}, axial{}; };

// All three daughters are coplanar in the rest frame. Choose real
// two-spinors. Pair legs 4,5 into a normalized spin-one probe and
// extract the three components of its quadratic polynomial exactly.
spin_sum project(const coefficients<C>& c) {
    const R x=c.x.real(),y=c.y.real(),z=c.z.real();
    const R a=std::sqrt(x+y), scale=std::sqrt(std::sqrt(c.q2.real()));
    auto state=[&](R r,R s) {
        using spinor=std::array<R,2>;
        std::array<spinor,6> lambda{{{}, {a,0}, {-std::sqrt(y*z)/a,std::sqrt(x)/a},
            {std::sqrt(x*z)/a,std::sqrt(y)/a},{r,s},{-s,r}}};
        // c already exchanges y and z for the opposite helicity.
        // Reorienting the plane changes only a common amplitude phase.
        auto bracket=[&](int i,int j,bool angle) -> C {
            const auto& u=lambda[i];
            const auto& v=lambda[j];
            const R det=scale*scale*(u[0]*v[1]-u[1]*v[0]);
            return angle || ((i>3)!=(j>3)) ? det : -det;
        };
        return primitive(c,bracket);
    };
    const R h=std::sqrt(.5L);
    auto u=state(1,0),v=state(0,1),w=state(h,h);
    auto norm=[&](C projection<C>::* field) {
        const auto mixed=[&](C projection<C>::* f){return 2.L*(w.*f)-(u.*f)-(v.*f);};
        return c.q2.real()*std::real(std::conj(u.tree)*(u.*field)+std::conj(v.tree)*(v.*field)
                 +.5L*std::conj(mixed(&projection<C>::tree))*mixed(field));
    };
    return {norm(&projection<C>::tree),norm(&projection<C>::open),norm(&projection<C>::axial)};
}

} // namespace

three_jet_formula symbolic_three_jet() {
    Algebra a;
    auto wrap=[&](Id i){return symbol{&a,i};};
    auto atom=[&](const char* name){return wrap(a.atom(name));};
    auto bracket=[&](int i,int j,bool angle) {
        auto spinor=[&](int k) {
            return a.call("Spinor",{a.atom("\"Helicity\""),a.atom(angle?"\"Angle\"":"\"Square\""),a.integer(k)});
        };
        return wrap(a.call("SpinorChain",{spinor(i),spinor(j)}));
    };
    const auto one=wrap(a.integer(1)),q=atom("s45"),x=atom("s12")/q,y=atom("s13")/q,z=atom("s23")/q;
    auto log=[&](symbol s){return wrap(a.call("Log",{(atom("mu2")/s).id}))+atom("I")*atom("Pi");};
    auto L0=[&](symbol u){return wrap(a.call("Log",{u.id}))/(one-u);};
    auto L1=[&](symbol u){return (L0(u)+one)/(one-u);};
    auto ls=[&](symbol u,symbol v) {
        auto li=[&](symbol t){return wrap(a.call("PolyLog",{a.integer(2),(one-t).id}));};
        return li(u)+li(v)+wrap(a.call("Log",{u.id}))*wrap(a.call("Log",{v.id}))
             -atom("Pi")*atom("Pi")/wrap(a.integer(6));
    };
    auto f=[&](symbol m){return wrap(a.call("LoopAxialF",{m.id,a.integer(0),atom("s12").id,q.id}));};
    const coefficients<symbol> c{q,x,y,z,atom("Nc"),one/wrap(a.integer(2)),
        log(atom("s12")),log(atom("s13")),log(atom("s23")),log(q),
        ls(x,y),ls(x,z),ls(y,z),L0(z),L1(z),L0(one/z),L1(one/z),L0(one/x),L1(one/x),
        wrap(a.integer(2))*q*(f(atom("mDown"))-f(atom("mUp")))};
    const auto p=primitive(c,bracket);
    auto out=[&](symbol s){return amp_expression(a,s.id,std::vector<std::string>(5,"0"));};
    return {out(p.tree),out(p.open),out(p.axial)};
}

jet_helicity three_jet_amplitude(const std::array<box_spinors,5>& legs,R mu,R up,R down,unsigned nc) {
    auto bracket=[&](int i,int j,bool angle) {
        const auto& u=angle?legs[i-1].angle:legs[i-1].square;
        const auto& v=angle?legs[j-1].angle:legs[j-1].square;
        const C det=u[0]*v[1]-v[0]*u[1];
        return angle?-det:det;
    };
    auto s=[&](int i,int j) {
        const C p=bracket(i,j,true)*bracket(j,i,false);
        check(std::abs(p.imag())<=1.e-11L*std::abs(p.real()),"Expected real decay kinematics");
        return p.real();
    };
    auto c=numeric(s(1,2),s(1,3),s(2,3),mu,nc,0);
    const R q=c.q2.real(),x=c.x.real();
    check(std::abs(q-s(4,5))<=1.e-11L*q,"Inconsistent parent invariant");
    for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
        C sum{};
        for (const auto& l:legs) sum+=l.angle[i]*l.square[j];
        check(std::abs(sum)<=1.e-10L*std::sqrt(q),"Three-jet momenta do not sum to zero");
    }
    check(up>=0 && down>=0,"Negative doublet mass");
    if (down!=up) c.axial_difference=axial_triangle(x,q,down)-axial_triangle(x,q,up);
    const auto p=primitive(c,bracket);
    return {p.tree,p.open,p.axial};
}

three_jet_value three_jet_decay(const three_jet_current& current,R s12,R s13,R s23,R mu,R alpha_s) {
    const R q=s12+s13+s23, x=s12/q, n=current.nc, cf=(n-1/n)/2;
    const R v=current.vector, a=current.axial,g2=v*v+a*a;
    check(s12>0 && s13>0 && s23>0 && x<1 && std::isfinite(q),"Expected interior decay invariants");
    check(mu>0 && alpha_s>0 && n>=2 && g2>0,"Invalid three-jet inputs");
    C axial{};
    for (const auto& d:current.doublets) {
        check(d.upper_mass>=0 && d.lower_mass>=0,"Negative doublet mass");
        if (d.lower_mass!=d.upper_mass)
            axial+=2*d.upper_axial*(axial_triangle(x,q,d.lower_mass)-axial_triangle(x,q,d.upper_mass));
    }
    spin_sum total{};
    for (bool swap:{false,true}) {
        const auto c=numeric(s12,swap?s23:s13,swap?s13:s23,mu,n,axial);
        const auto p=project(c);
        total.born+=p.born;
        total.open+=p.open;
        total.axial+=p.axial;
    }
    // Color conservation in the unique fundamental-antifundamental-adjoint tensor.
    using leg=color_leg;
    const auto poles=massless_virtual_poles({leg::fundamental,leg::fundamental,leg::adjoint},
        {{0,1,s12,1/(2*n)},{0,2,s13,-n/2},{1,2,s23,-n/2}},mu*mu,current.nf,current.nc);
    const R born=8.L/3*n*cf*4*pi*alpha_s*g2*total.born;
    const R singlet=-a*total.axial/(g2*total.born);
    const R finite=total.open/total.born+singlet;
    check(std::isfinite(born) && std::isfinite(finite),"Nonfinite three-jet projection");
    return {born,2*poles.double_pole.real(),2*poles.single_pole.real(),finite,singlet};
}

} // namespace hepcat::sm_loop
