// Supply the HEPCAT models directory as the first argument.
// The symbolic path reads only the elementary amplitudes of model 3.
// The older numerical path independently opens model 4's four-fermion row.
#include "qed_loop_symbolic.hpp"
#include "qed_loop_amplitude.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hepcat::qed_loop;
unsigned tests=0;
real worst=0;

void check(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

void close(value x,value y,const char* label) {
    const real err=std::abs(x-y)/std::max({1.L,std::abs(x),std::abs(y)});
    if (!(err<3.e-10L)) {
        std::cerr<<label<<" symbolic "<<x<<" reference "<<y<<'\n';
        throw std::runtime_error("QED coefficient mismatch");
    }
    worst=std::max(worst,err);
    ++tests;
}

void compare(coefficients x,coefficients y) {
    close(x.A,y.A,"A");
    close(x.B,y.B,"B");
    close(x.Pi,y.Pi,"Pi");
}

void compare(const result& x,const result& y) {
    const auto& a=x.dimensional;
    const auto& b=y.dimensional;
    compare(a.pole,b.pole);
    compare(a.finite,b.finite);
    compare(a.on_shell,b.on_shell);
    compare(x.regulated,y.regulated);
    compare(x.pv_subtracted,y.pv_subtracted);
    compare(x.on_shell,y.on_shell);
    close(a.delta2_pole,b.delta2_pole,"Z2 pole");
    close(a.delta3_pole,b.delta3_pole,"Z3 pole");
    close(a.mass_shift_pole,b.mass_shift_pole,"mass pole");
    close(a.delta2_finite,b.delta2_finite,"Z2 finite");
    close(a.delta3_finite,b.delta3_finite,"Z3 finite");
    close(a.mass_shift_finite,b.mass_shift_finite,"mass finite");
    close(x.delta2,y.delta2,"PV Z2");
    close(x.delta3,y.delta3,"PV Z3");
    close(x.mass_shift,y.mass_shift,"PV mass");
}

void vertex(const hepcat::model& cubic,const hepcat::model& catalog) {
    const auto f=sew_form_factors(cubic);
    std::cout<<"F1-1 density = "<<f.F1_minus_one.latex()<<"\nF2 density = "<<f.F2.latex()<<'\n';
    check(f.F1_minus_one.mathematica(false).find("LoopX[1]")!=std::string::npos &&
          f.F1_minus_one.latex().find("\\ln")!=std::string::npos &&
          f.F2.str().find("LoopLambda")!=std::string::npos,"Missing symbolic vertex inputs");
    const real pi=std::acos(-1.L);
    const auto soft=f.integrate({1,1,0,0,1},0,12);
    close(soft[0],0,"charge normalization");
    close(soft[1],1/(8*pi*pi),"zero-mass photon magnetic moment");
    for (parameters p:{parameters{1,1,.5L,8,1},parameters{2,.67L,.75L,10,2}}) {
        const one_loop full(cubic,catalog,p);
        for (real k:{0.L,.25L*p.mass,.75L*p.mass}) {
            const real m=p.mass,E=std::hypot(m,k),s=-4*k*k;
            const auto projected=f.integrate(p,s,40);
            const auto fine=f.integrate(p,s,56);
            const auto at=f.sample(p,s,.15L,.35L),swap=f.sample(p,s,.35L,.15L);
            for (int i:{0,1}) {
                close(projected[i],fine[i],"form factor refinement");
                close(at[i],swap[i],"symmetric triangle");
            }
            // In this frame a time probe preserving spin gives V=2m,
            // T=-2k^2/m. A transverse spin flip gives V=T=2k.
            // The unprojected cycle includes the common tree coupling -e.
            const auto in=electron_state({E,0,0,-k},m,0);
            auto amplitude=[&](int spin,momentum probe) {
                const auto out=electron_state({E,0,0,k},m,spin,true);
                const external photon{leg::photon,{0,0,0,2*k},probe};
                return full.evaluate({in,out,photon},36);
            };
            close(amplitude(0,{1,0,0,0}),-2*p.charge*(m*fine[0]-k*k/m*fine[1]),"time probe");
            close(amplitude(1,{0,1,0,0}),-2*p.charge*k*(fine[0]+fine[1]),"transverse probe");
        }
    }
}
} // namespace

int main(int argc,char** argv) try {
    using namespace hepcat::qed_loop;
    const auto folder=argc>1?argv[1]:"models";
    const hepcat::model cubic(folder,3,"QED",3),catalog(folder,4,"QED",4);
    vertex(cubic,catalog);
    const real unit_charge=4*std::acos(-1.L);
    for (auto scheme:{spin_scheme::dimensional_reduction,spin_scheme::conventional}) {
        const auto f=sew_two_point(cubic,scheme);
        const bool conventional=scheme==spin_scheme::conventional;
        check(f.bare.A.str().find("LoopS")!=std::string::npos &&
              f.bare.B.str().find("ModelParameter")!=std::string::npos &&
              f.delta2.str().find("Prime")!=std::string::npos &&
              f.bare.Pi.mathematica(false).find("LoopB2")!=std::string::npos &&
              f.bare.Pi.latex().find("B_2")!=std::string::npos,
              "Missing exact symbolic inputs or projections");
        std::cout<<"A(s) = "<<f.bare.A.latex()<<"\nB(s) = "<<f.bare.B.latex()
                 <<"\nPi(s) = "<<f.bare.Pi.latex()<<'\n';
        for (parameters p:{parameters{1,unit_charge,.25L,8,1},parameters{2,.48L,.25L,13,3}}) {
            const two_point previous(cubic,catalog,p);
            for (real z:{-8.L,-.001L,0.L,1.L,1.5625L,2.L,4.L,5.L,9.L}) {
                const real s=z*p.mass*p.mass;
                const auto x=f.evaluate_regulated(p,s);
                for (auto route:{method::sewing,method::dispersion})
                    compare(x,previous.evaluate(s,route,scheme));
            }
            for (auto* expr:{&f.on_shell.A,&f.on_shell.B,&f.on_shell.Pi,
                             &f.regulated.A,&f.regulated.B,&f.regulated.Pi,
                             &f.pv_subtracted.A,&f.pv_subtracted.B,&f.pv_subtracted.Pi})
                close(evaluate_two_point(*expr,cubic,p,2).uv,0,"UV cancellation");
        }
        // The photon insertion is multiplied by 1/s. A rounded
        // subtraction at zero can therefore mimic a pole. Check the
        // finite limit for a nontrivial subtraction scale and both
        // directions of approach to the origin.
        const parameters small{1,unit_charge,.5L,8,2};
        const two_point current(cubic,catalog,small);
        for (real s:{-1.e-20L,1.e-20L,-1.e-13L,1.e-13L}) {
            // 8 times the integral of x^2 (1-x)^2 from zero to one.
            const real slope=4.L/15;
            const real pv=slope*(1-2.L/64+1.L/127);
            const auto symbolic=f.evaluate_regulated(small,s);
            close(symbolic.on_shell.Pi/s,slope,"symbolic photon slope");
            close(symbolic.pv_subtracted.Pi/s,pv,"symbolic PV slope");
            for (auto route:{method::sewing,method::dispersion}) {
                const auto x=current.evaluate(s,route,scheme);
                close(x.on_shell.Pi/s,slope,"photon slope");
                close(x.dimensional.on_shell.Pi/s,slope,"dimensional photon slope");
                close(x.pv_subtracted.Pi/s,pv,"PV photon slope");
            }
        }
        // Set lambda to zero before expanding the pole derivative in epsilon.
        const parameters soft{1,unit_charge,0,0,1};
        const auto z=evaluate_two_point(f.delta2,cubic,soft,1);
        const auto m=evaluate_two_point(f.mass_shift,cubic,soft,1);
        close(z.uv,-1,"massless Z2 UV");
        close(z.ir,-2,"massless Z2 IR");
        close(z.finite,conventional?-4:-5,"massless Z2 finite");
        close(m.uv,3,"mass UV");
        close(m.ir,0,"mass IR");
        close(m.finite,conventional?4:5,"mass finite");
    }
    std::cout<<tests<<" QED symbolic comparisons passed, maximum scaled error "<<worst<<'\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
