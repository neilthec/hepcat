// The principal-value moments and their derivatives are tested against
// separate spin sums on the cut, unpinched radial moments and pole identities.
#include "sm_fermion_loop.hpp"
#include "loop_integral.hpp"
#include "fermion-madloop/check.hpp"
#include "model.hpp"
#include "higgs_triangle.hpp"
#include "higgs_zgamma_fermion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
using sector=fermion_sector;
constexpr R pi=3.141592653589793238462643383279502884L;

struct audit {
    std::size_t samples=0;
    R worst=0;
    void close(C a,C b,const std::string& label,R tolerance=5.e-11L) {
        const R error=std::abs(a-b)/std::max({1.L,std::abs(a),std::abs(b)});
        if (!(error<tolerance)) {
            std::cerr<<label<<"  got "<<a<<", expected "<<b<<", error "<<error<<'\n';
            throw std::runtime_error("Fermion sewing mismatch");
        }
        worst=std::max(worst,error);
        ++samples;
    }
    void terms(ew_term a,ew_term b,const std::string& label) {
        close(a.uv,b.uv,label+" UV");
        close(a.ir,b.ir,label+" IR");
        close(a.finite,b.finite,label+" finite");
    }
    void report(const char* label) const {
        std::cout<<label<<": "<<samples<<" components, largest scaled discrepancy "<<worst<<'\n';
    }
};

void poles(const hepcat::model& sm,ew_inputs p) {
    audit a;
    constexpr R alpha_s=.114L;
    const fermion_loop f(sm,p,alpha_s);
    const char* names[]={"t","b","c","s","u","d","e","m","l","ne","nm","nl"};
    for (unsigned i=0;i<12;++i) {
        const std::string name=names[i];
        const R m=i<9?p.masses[i]:0;
        for (auto k:{sector::qed,sector::qcd}) {
            const auto ct=f.on_shell(name,k);
            const R charge=i>=9?0:i>=6?-1:i%2?-1.L/3:2.L/3;
            const R unit=(k==sector::qed?p.alpha*charge*charge:i<6?4*alpha_s/3:0)/(4*pi);
            const R finite=m?4+6*std::log(p.scale/m):0;
            a.terms(ct.mass,{-3*m*unit,0,-finite*m*unit},name+" mass");
            const ew_term field{-unit,m?-2*unit:unit,-finite*unit};
            a.terms(ct.left,field,name+" L");
            a.terms(ct.right,field,name+" R");
        }
        const auto ren=f.renormalized(name,m*m);
        if (i>=9) {
            a.terms(ren.right.value,{},name+" RH neutrino");
            a.terms(ren.scalar.value,{},name+" massless neutrino");
        }
        if (ren.slope_defined!=(i>=9 || m>0)) throw std::runtime_error("Scaleless slope handling");
        for (unsigned part=0;part<3;++part) {
            auto component=[part](const ew_term& x) {return !part?x.uv:part==1?x.ir:x.finite.real();};
            const R l=component(ren.left.value),r=component(ren.right.value),b=component(ren.scalar.value);
            const R d=m*m*(component(ren.left.slope)+component(ren.right.slope))+2*m*component(ren.scalar.slope);
            a.close(l-r,0,name+" axial pole subtraction");
            a.close(.5L*m*(l+r)+b,0,name+" pole mass");
            a.close(l+d,0,name+" unit residue");
        }
        const auto at=f.self_energy(name,-8100);
        const auto plus=f.self_energy(name,-8099.92L),minus=f.self_energy(name,-8100.08L);
        for (auto member:{&fermion_self_energy::left,&fermion_self_energy::right,&fermion_self_energy::scalar})
            a.close((at.*member).slope.finite*8100.L,
                    ((plus.*member).value.finite-(minus.*member).value.finite)*(8100.L/.16L),
                    name+" space-like slope",2.e-8L);
    }
    a.report("Residues, derivatives and exact electromagnetic and strong shifts");
}

// For a space-like top momentum integrate the shifted spin products
// *without* cancelling either pole. q=x p+u and k=(1-x)p-u. The angular
// average of k adj(q) k has a term x (1-x)^2 s and a radial term
// (x-2+2 x/D) u^2. Its integrated radial moment is D A(Delta)/2.
void direct(const hepcat::model& sm) {
    ew_inputs p;
    p.masses[1]=31;
    const fermion_loop f(sm,p);
    const R t=p.masses[0],e2=p.alpha/(4*pi);
    const auto z=neutral_current(sm,"t",p.mz,p.mw);
    const R sw=std::sqrt(1-p.mw*p.mw/(p.mz*p.mz));
    audit test;
    for (R s:{-27000.L,0.L,2700.L}) {
        R left=0,right=0,scalar=0;
        auto integrate=[&](R m,R M,R l,R r,bool higgs=false) {
            detail::quadrature(128,[&](R x,R w) {
                const R y=1-x,delta=m*m*y+M*M*x-s*x*y;
                const R B=std::log(p.scale*p.scale/delta),A=delta*(1+B);
                const R triple=x*y*y*s*B+(3*x-4)*A-(x-2)*delta;
                const R pair=y*y*s*B+2*A-delta;
                const R kin=higgs?-x*B:2*x*(1-B)-triple/(M*M);
                const R like=higgs?-B:4*B-2-pair/(M*M);
                left+=w*l*l*kin;
                right+=w*r*r*kin;
                scalar+=w*l*r*m*like;
            });
        };
        const R yt=t/(2*p.mw*sw);
        integrate(t,p.mh,yt,yt,true);
        integrate(t,p.mz,z.vector_charge+z.axial_charge,z.vector_charge-z.axial_charge);
        integrate(p.masses[1],p.mw,1/(std::sqrt(2.L)*sw),0);
        const auto v=f.self_energy("t",s,sector::weak);
        test.close(v.left.value.finite,e2*left,"unpinched left");
        test.close(v.right.value.finite,e2*right,"unpinched right");
        test.close(v.scalar.value.finite,e2*scalar,"unpinched scalar");
    }
    test.report("Unpinched angular integration");
}

// Integrate the actual open 2x2 products before the adjugate identity,
// without reducing the tensor to either scalar moment or removing a pole.
void dyads(const hepcat::model& sm) {
    namespace li=hepcat::loop_sewing::integral;
    using P=li::polynomial;
    using M=std::array<P,4>;
    auto mul=[](const M& a,const M& b) {
        M c{};
        for (unsigned i=0;i<2;++i) for (unsigned j=0;j<2;++j)
            for (unsigned n=0;n<2;++n) c[2*i+j]+=a[2*i+n]*b[2*n+j];
        return c;
    };
    ew_inputs in;
    in.masses[1]=31;
    const fermion_loop f(sm,in);
    const auto z=neutral_current(sm,"t",in.mz,in.mw);
    const R mt=in.masses[0],sw=std::sqrt(1-in.mw*in.mw/(in.mz*in.mz));
    const R yt=mt/(2*in.mw*sw);
    const M q{P::variable(0),P::variable(1),P::variable(2),P::variable(3)};
    const M aq{q[3],-q[1],-q[2],q[0]};
    const P D=P(4.L)-2.L*P::variable(5),t2=P::variable(4)*P::variable(4);
    audit test;
    for (const auto& p:{li::momentum(10,121,29,51),li::momentum(5,4,0,3),li::momentum(60,20,15,-10)}) {
        const R s=li::inner(p,p).real();
        const auto projected=f.self_energy("t",s,sector::weak);
        M k{};
        li::dyad minus{};
        for (unsigned i=0;i<4;++i) {
            k[i]=P(p[i])-q[i];
            minus[i]=-p[i];
        }
        auto triple=mul(mul(k,aq),k);
        // q_perp=-k_perp, q_perp^2=-t^2. Projecting the open ends
        // leaves t^2 (2 k + q) from the two orthogonal insertions.
        for (unsigned i=0;i<4;++i) triple[i]+=t2*(2.L*k[i]+q[i]);
        const P kk=k[0]*k[3]-k[1]*k[2]-t2;
        for (unsigned order:{40u,80u}) {
            li::result scalar{},left[4]{},right[4]{};
            auto sew=[&](R m,R b,R l,R r,bool h=false) {
                const std::vector<li::link> lines{{{},m},{minus,b}};
                auto integrate=[&](const P& numerator) {
                    return li::moment_integral(lines,numerator,{in.scale,order}).evaluate();
                };
                const R unit=in.alpha/(4*pi);
                scalar+=integrate((unit*l*r*m)*(h?P(-1.L):D-(1/(b*b))*kk));
                for (unsigned i=0;i<4;++i) {
                    const P kinetic=h ? -q[i] : (P(2.L)-D)*q[i]-(1/(b*b))*triple[i];
                    left[i]+=integrate((unit*l*l)*kinetic);
                    right[i]+=integrate((unit*r*r)*kinetic);
                }
            };
            sew(mt,in.mh,yt,yt,true);
            sew(mt,in.mz,z.vector_charge+z.axial_charge,z.vector_charge-z.axial_charge);
            sew(in.masses[1],in.mw,1/(std::sqrt(2.L)*sw),0);
            auto match=[&](li::result raw,ew_term want,C entry) {
                test.close(raw.uv,entry*want.uv,"dyad UV");
                test.close(raw.finite,entry*want.finite,"dyad finite");
            };
            match(scalar,projected.scalar.value,1.L);
            for (unsigned i=0;i<4;++i) {
                match(left[i],projected.left.value,p[i]);
                match(right[i],projected.right.value,p[i]);
            }
        }
    }
    test.report("Unreduced dyads with orthogonal loop momentum");
}

void width(const hepcat::model& sm) {
    // Only bW contributes to the weak cut on the top mass shell.
    // Check the width against the integrated tree spin sum at mb = 0.
    ew_inputs p;
    p.masses[1]=0;
    audit a;
    for (R m:{100.L,173.L,245.L}) {
        p.masses[0]=m;
        const auto f=fermion_loop(sm,p).renormalized("t",m*m,sector::weak);
        const R sw2=1-p.mw*p.mw/(p.mz*p.mz);
        const R momentum=(m*m-p.mw*p.mw)/(2*m),energy=m-momentum;
        // In the top rest frame take b along +z. Its left spinor picks
        // the second row of each W dyad. Sum the two transverse states
        // and the normalized longitudinal state over the two top spinors.
        const std::array<C,2> x{1,0},y{C(0,1),0},z{0,(momentum+energy)/p.mw};
        R squared=0;
        for (auto row:{x,y,z}) for (C element:row)
            squared+=std::norm(std::sqrt(2*momentum)*element*std::sqrt(m));
        const R tree=momentum/(8*pi*m*m)*(2*pi*p.alpha/sw2)*squared/2;
        const R cut=-m*(f.left.value.finite+f.right.value.finite).imag()-2*f.scalar.value.finite.imag();
        a.close(cut,tree,"top decay width");
    }
    a.report("Top width from the weak cut");
}
} // namespace

int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Expected the HEPCAT models directory");
    std::cout<<std::setprecision(13);
    std::cerr<<std::setprecision(13);
    const hepcat::model sm(argv[1],1,"SM",4);
    poles(sm,{});
    ew_inputs massless;
    massless.masses={173};
    massless.scale=140;
    poles(sm,massless);
    direct(sm);
    dyads(sm);
    width(sm);
    check_fermion_madloop(sm,std::filesystem::path(__FILE__).parent_path()/"fermion-madloop");
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
