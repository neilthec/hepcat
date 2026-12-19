// Signed two-point regressions in units of e^2/(16 pi^2), including finite
// counterterms. All fixtures use the constructive models, with no reference model.
#include "qed_loop.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
namespace fs = std::filesystem;
using hepcat::model;
using namespace hepcat::qed_loop;
constexpr real pi = 3.141592653589793238462643383279502884L;
constexpr real sq(real x) { return x*x; }
constexpr real unit(real e) { return sq(e/(4*pi)); }
constexpr method routes[] = {method::sewing, method::dispersion};

void near(value actual, value expected, std::string label, real tolerance=3.e-10L) {
    if (std::abs(actual-expected) <= tolerance*(1+std::abs(expected))) return;
    std::ostringstream error;
    error << std::setprecision(17) << label << " expected " << expected << ", got " << actual;
    throw std::runtime_error(error.str());
}
void check(coefficients c, real scale, coefficients reference, const std::string& where) {
    near(c.A/scale,reference.A,where+" A");
    near(c.B/scale,reference.B,where+" B");
    near(c.Pi/scale,reference.Pi,where+" Pi");
}
template<class F> void reject(F test, const std::string& where) {
    try { test(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("Invalid input accepted in "+where);
}

// For lambda=m and mu=m the shared electron logarithm at the pole
// integrates to 2-pi/sqrt(3). Its derivative in s/m^2 is 2pi/(3sqrt(3))-1.
void equal_masses(const model& c, const model& a) {
    const two_point loop(c,a,{1,1,1,8,1});
    const real u=unit(1), f=2-pi/std::sqrt(3.L), df=2*pi/(3*std::sqrt(3.L))-1;
    for (auto route:routes) {
        auto zero=loop.evaluate(0,route);
        auto pole=loop.evaluate(1,route);
        auto edge=loop.evaluate(4,route);
        const auto& d=pole.dimensional;
        check(d.pole,u,{-1,4,4.L/3},"UV residues");
        near(d.mass_shift_pole/u,3,"mass pole");
        near(d.delta2_pole/u,-1,"electron field pole");
        near(d.delta3_pole/u,-4.L/3,"photon field pole");
        check(zero.dimensional.finite,u,{},"zero invariant");
        check(edge.dimensional.finite,u,{-2,8,32.L/9},"double threshold");
        near(d.finite.A/u,-f,"electron pole A");
        near(d.finite.B/u,4*f,"electron pole B");
        near(d.mass_shift_finite/u,3*f,"finite mass shift");
        near(d.delta2_finite/u,-f+6*df,"finite residue subtraction");
        near(d.delta3_finite/u,0,"charge normalization");
        check(zero.on_shell,u,{f-6*df,-4*f+6*df,0},"subtracted at zero");
        check(d.on_shell,1,pole.on_shell,"on-shell regulator agreement");
        near(pole.on_shell.A/u,-6*df,"on-shell slope");
        near(pole.on_shell.B/u,6*df,"on-shell mass");
    }
}

// Independent scalar reference, obtained with 45-decimal quadrature over
// x in [0,1]. With z=s/m^2 and r=lambda/m integrate (-2(1-x),4) times
// log(mu^2/m^2)-log(x+(1-x)r^2-z*x*(1-x)). For Pi integrate 8x(1-x)
// times log(mu^2/m^2)-log(1-z*x*(1-x)). Subtract one heavy photon for
// A,B and charged masses squared m^2,M^2,2M^2-m^2 with weights 1,-2,1 for Pi.
void reference(const model& c, const model& a, real m, real charge) {
    const two_point loop(c,a,{m,charge,m/2,7*m,3*m});
    const real u=unit(charge);
    for (auto route:routes) {
        auto v=loop.evaluate(-2*m*m,route);
        auto& d=v.dimensional;
        check(d.finite,u,{-2.459519563636749811L,9.176621710564184768L,2.485188325337181399L},
              "bare dimensional finite part");
        check(v.regulated,u,{-3.686264032935797996L,12.351494017274606359L,3.850316287575604304L},
              "finite regulator");
        check(v.on_shell,u,{-1.685643026753561178L,-.610664360555323856L,-4.L/9},
              "subtracted");
        check(d.on_shell,1,v.on_shell,"two regulator limits");
        near(d.mass_shift_finite/(u*m),9.013409534236319990L,"dimensional mass");
        near(d.delta2_finite/u,-.773876536883188634L,"dimensional residue");
        near(d.delta3_finite/u,-2.929632769781625844L,"dimensional charge");
        near(v.mass_shift/(u*m),10.87224595955165089L,"regulated mass");
        near(v.delta2/u,-2.041641141313457009L,"regulated residue");
        near(v.delta3/u,-4.278572823623827361L,"regulated charge");
    }
}

// Dimensionless s derivatives by a five-point stencil. The finite PV
// counterterms must cancel the regulated pole and residue *before* M->infinity.
void slopes(const model& c,const model& a) {
    const real m=0.51099895L, e=std::sqrt(4*pi/137.035999L), u=unit(e);
    const two_point loop(c,a,{m,e,.25L*m,12*m,1.7L*m});
    for (auto route:routes) {
        const real h=.0005L;
        for (int z:{0,1}) {
            auto at=[&](real x){return loop.evaluate(x*sq(m),route);};
            auto v=at(z), r=at(z+h), l=at(z-h), rr=at(z+2*h), ll=at(z-2*h);
            auto deriv=[&](auto f){return (8.L*(f(r)-f(l))-(f(rr)-f(ll)))/(12*h*u);};
            if (z==0) {
                near((v.regulated.Pi+v.delta3)/u,0,"PV zero charge");
                near(v.on_shell.Pi/u,0,"zero charge");
                near(deriv([](const result& x){return x.on_shell.Pi;}),4.L/15,"photon slope",1e-7L);
                continue;
            }
            near((v.regulated.A+v.regulated.B-v.mass_shift/m)/u,0,"PV mass shell");
            near((v.on_shell.A+v.on_shell.B)/u,0,"mass shell");
            auto bare=[](const result& x){return x.regulated.A+x.regulated.B;};
            auto sub=[](const result& x){return x.on_shell.A+x.on_shell.B;};
            near((v.regulated.A-v.delta2)/u+2.L*deriv(bare),0,"regulated unit residue",1e-7L);
            near(v.on_shell.A/u+2.L*deriv(sub),0,"unit pole residue",1e-7L);
        }
    }
}

// Independent two-body phase space including all artificial thresholds.
coefficients density(real z,real l,real m) {
    coefficients f{};
    if (z>sq(1+l)) {
        const real v=std::sqrt((1-sq(1+l)/z)*(1-sq(1-l)/z));
        f.A=-v*(1+(1-l*l)/z);
        f.B=4*v;
    }
    if (z>4*m*m) f.Pi=4.L/3*(1+2*m*m/z)*std::sqrt(1-4*m*m/z);
    return f;
}

void cuts(const model& c,const model& a) {
    const two_point loop(c,a,{2,.3L,1,10,4});
    const real u=unit(.3L);
    // Electron threshold 9/4, photon threshold 4. Heavy thresholds 36,100,196.
    for (real z:{-7.L,0.L,.25L,1.L,2.25L-1e-9L,2.25L,2.5L,4.L-1e-9L,4.L,5.L,36.L,50.L,100.L,150.L,196.L,220.L}) {
        const auto f=density(z,.5L,1), heavy=density(z,5,5);
        check(loop.cut(4*z),u,f,"cut at z="+std::to_string(z));
        const coefficients reg{f.A-heavy.A,f.B-heavy.B,
                               f.Pi-2.L*heavy.Pi+density(z,5,7).Pi};
        auto im=[](const coefficients& v)->coefficients{
            return {v.A.imag(),v.B.imag(),v.Pi.imag()};
        };
        const auto x=loop.evaluate(4*z,method::sewing), y=loop.evaluate(4*z,method::dispersion);
        auto tag=" at z="+std::to_string(z);
        for (auto p:{&x,&y}) {
            check(im(p->on_shell),pi*u,f,"absorptive part"+tag);
            check(im(p->dimensional.finite),pi*u,f,"bare imaginary part"+tag);
            check(im(p->regulated),pi*u,reg,"PV imaginary part"+tag);
        }
        check(x.on_shell,1,y.on_shell,"subtracted route comparison"+tag);
        check(x.regulated,1,y.regulated,"regulated route comparison"+tag);
        check(x.dimensional.finite,1,y.dimensional.finite,"dimensional route comparison"+tag);
    }
}

// Keep the heavy charged masses squared exact. Reconstructing them by
// squaring a rounded square root can generate a spurious absorptive part.
void threshold_edges(const model& c,const model& a) {
    const real u=unit(1), M=100, z=4*(2*M*M-1);
    const two_point loop(c,a,{1,1,.5L,M,1});
    const real spectral=(density(z,.5L,1).Pi-2.L*density(z,.5L,M).Pi).real();
    for(auto route:routes) {
        auto pv=loop.evaluate(z,route).regulated;
        near(pv.Pi.imag()/(pi*u),spectral,"second heavy threshold");
        const real below=4-1e-9L, h=std::sqrt((4-below)/below);
        const real closed=4.L/3*(5.L/3+4/below-2*h*(1+2/below)*std::atan(1/h));
        near(loop.evaluate(below,route).on_shell.Pi/u,closed,"approach to pair threshold");
    }
}

// Resolve the soft endpoint with a deliberately small photon mass.
// Independent quadrature split at x=lambda/m in the pole integrals.
void soft_limit(const model& c,const model& a) {
    const real u=unit(1);
    const two_point loop(c,a,{1,1,1e-5L,32,1});
    for(auto route:routes) {
        const auto d=loop.evaluate(1,route).dimensional;
        near(d.finite.A/u,-2.999937172852102317L,"soft limit A");
        near(d.finite.B/u,7.999874341299028165L,"soft limit B");
        near(d.mass_shift_finite/u,4.999937168446925848L,"soft mass shift");
        near(d.delta2_finite/u,41.05179610706052726L,"soft residue logarithm");
    }
}

// The D_s continuation changes only a local constant, even above a cut.
// Verify the bare conversion and its removal by the two pole conditions.
void spin_count(const model& c,const model& a) {
    const real m=2.5L,e=.31L,u=unit(e);
    const two_point loop(c,a,{m,e,m/4,10*m,3*m});
    for(auto route:routes) for(real z:{-1.L,1.L,5.L}) {
        auto dred=loop.evaluate(z*m*m,route);
        auto cdr=loop.evaluate(z*m*m,route,spin_scheme::conventional);
        const auto& d=dred.dimensional;
        const auto& f=cdr.dimensional;
        check(f.pole,u,{-1,4,4.L/3},"conventional pole residues");
        check(f.finite,u,{d.finite.A/u+1.L,d.finite.B/u-2.L,d.finite.Pi/u},
              "finite spin conversion");
        near((f.mass_shift_finite-d.mass_shift_finite)/(m*u),-1,"conventional mass");
        near((f.delta2_finite-d.delta2_finite)/u,1,"conventional residue");
        near((f.delta3_finite-d.delta3_finite)/u,0,"conventional photon");
        check(f.on_shell,1,d.on_shell,"spin prescription independence");
        check(cdr.regulated,1,dred.regulated,"PV independence of spin prescription");
    }
}

void scales(const model& c,const model& a) {
    const two_point x(c,a,{1,1,.25L,4,1}), mu(c,a,{1,1,.25L,4,2}), M(c,a,{1,1,.25L,32,1});
    const real u=unit(1),L=std::log(4.L);
    for(auto route:routes) {
        auto v=x.evaluate(-1,route), w=mu.evaluate(-1,route), y=M.evaluate(-1,route);
        auto& d=v.dimensional;
        auto& f=w.dimensional;
        check(w.on_shell,1,v.on_shell,"mu independence");
        check(y.on_shell,1,v.on_shell,"heavy-mass independence");
        check(w.regulated,1,v.regulated,"PV independence of mu");
        check(y.dimensional.finite,1,d.finite,"dimensional independence of PV masses");
        check({f.finite.A-d.finite.A,f.finite.B-d.finite.B,f.finite.Pi-d.finite.Pi},
              u*L,{-1,4,4.L/3},"logarithmic scale dependence");
        near((f.mass_shift_finite-d.mass_shift_finite)/(u*L),3,"mass shift running");
        near((f.delta2_finite-d.delta2_finite)/(u*L),-1,"residue running");
        near((f.delta3_finite-d.delta3_finite)/(u*L),-4.L/3,"charge running");
        near((y.delta3-v.delta3)/u,4.L/3*std::log((2*sq(32)-1)/sq(sq(32))
                            /(2*sq(4)-1)*sq(sq(4))),"finite PV scale change");
    }
}

// Use the installed particle definitions with tiny private amplitude files.
// Never edit the user's models or copy the higher-multiplicity catalog.
struct fixture {
    fs::path dir=fs::temp_directory_path()/
        ("hepcat-qed-loop-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fixture() {
        if (!fs::create_directory(dir)) throw std::runtime_error("Cannot create test directory");
    }
    ~fixture() {std::error_code ec; fs::remove_all(dir,ec);}
    model load(const std::string& rows) const {
        std::ofstream file(dir/"amps3.mdl");
        file<<"P1|P2|P3|P4|Factor|Amplitude/Factor\n"<<rows<<"======\n";
        file.close();
        if(!file) throw std::runtime_error("Cannot write loop model fixture");
        return model(dir,3,"QED",4);
    }
};

// Cross the two charged pairs, reverse selected brackets and use both
// complementary poles. Compare the exchanged-tree closure with the
// two-body sum from the other pairing on both sides of the cuts.
void tree_pairings(const fs::path& source,const model& cubic,const model& catalog) {
    fixture f;
    for(const auto name:{"vars3.mdl","func3.mdl","prtcls3.mdl"})
        fs::copy_file(source/name,f.dir/name);
    const parameters p{1,.31L,.5L,5,2};
    const two_point installed(cubic,catalog,p);
    const std::string prefix="e|E|E|e|-2*EE^2|((<32>*[41]+<42>*[31]+<41>*[32]+<31>*[42])/s34-(";
    const std::string suffix=")/s24)\n";
    const auto crossed=f.load(prefix+"<32>*[14]+<34>*[12]+<14>*[32]+<12>*[34]"+suffix);
    const two_point probe(cubic,crossed,p);
    for(real s:{-2.L,3.L,6.L}) {
        const auto expected=installed.evaluate(s,method::dispersion).dimensional;
        const auto sewn=probe.evaluate(s,method::sewing).dimensional;
        check(sewn.finite,1,expected.finite,"crossed electron current and photon cycle");
        check(sewn.on_shell,1,probe.evaluate(s,method::dispersion).dimensional.on_shell,
              "crossed current with on-shell subtractions");
    }
    for(const auto swapped:{"<32>*[14]+<34>*[12]+<14>*[32]+<21>*[34]",
                            "<32>*[14]+<34>*[12]+<14>*[23]+<12>*[34]"}) {
        const auto wrong=f.load(prefix+swapped+suffix);
        reject([&]{two_point test(cubic,wrong,p);},"one misoriented s13 spinor pairing");
    }
}

void invalid(const fs::path& source,const model& c,const model& a) {
    const parameters p{1,1,.5L,5,1};
    const two_point loop(c,a,p);
    const real nan=std::numeric_limits<real>::quiet_NaN();
    reject([&]{loop.evaluate(nan,method::sewing);},"nonfinite invariant");
    reject([&]{loop.cut(nan);},"nonfinite cut");
    reject([&]{loop.evaluate(1,static_cast<method>(-1));},"invalid route");
    for(parameters q:{parameters{0,1,.5L,5,1},{1,0,.5L,5,1},{1,1,0,5,1},
                      {1,1,1,1,1},{1,1,3,2,1},{1,1,.5L,5,0},{1,nan,.5L,5,1}})
        reject([&]{two_point probe(c,a,q);},"parameters");
    reject([&]{two_point probe(c,c,p);},"missing four-electron tree");

    fixture f;
    for(const auto name:{"vars3.mdl","func3.mdl","prtcls3.mdl"})
        fs::copy_file(source/name,f.dir/name);
    const std::string first="e|E|A.+||-Sqrt[2]*EE|x12*<12>\n";
    const auto changed=f.load(first+"e|E|A.-||Sqrt[2]*EE|xt12*[12]\n");
    reject([&]{two_point probe(changed,a,p);},"one reversed chiral coupling");
    const std::string brackets="((<23>*[14]+<24>*[13]+<14>*[23]+<13>*[24])/s12"
                               "+(<23>*[14]-<34>*[12]+<14>*[23]-<12>*[34])/s13)\n";
    const auto valid=f.load("e|E|E|e|-2*EE^2|"+brackets);
    const two_point positive_control(c,valid,p);
    const auto wrong=f.load("e|E|E|e|-3*EE^2|"+brackets);
    reject([&]{two_point probe(c,wrong,p);},"changed four-electron normalization");
}

} // namespace

int main(int argc,char** argv) try {
    if(argc!=2) throw std::invalid_argument("Expected the HEPCAT models directory");
    const model cubic(argv[1],3,"QED",3), catalog(argv[1],4,"QED",4);
    equal_masses(cubic,catalog);
    reference(cubic,catalog,1,1);
    reference(cubic,catalog,.51099895L,-.30282212L);
    reference(cubic,catalog,.00051099895L,.30282212L);
    slopes(cubic,catalog);
    cuts(cubic,catalog);
    soft_limit(cubic,catalog);
    threshold_edges(cubic,catalog);
    spin_count(cubic,catalog);
    scales(cubic,catalog);
    tree_pairings(argv[1],cubic,catalog);
    invalid(argv[1],cubic,catalog);
    std::cout<<"QED two-point tests passed for sewing and dispersion.\n";
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
