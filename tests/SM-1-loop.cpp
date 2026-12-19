// From the repository root
// cmake -S csource -B tests/results/higgs -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
// cmake --build tests/results/higgs --target hepcat-sm-loop test_higgs_two_photons -j2
// tests/results/higgs/hepcat-sm-loop models
// ctest --test-dir tests/results/higgs -R '^higgs_two_photons$' --output-on-failure
//
// Supply only the models directory for the original top and W calculation.
// Append ew for the two-point calculation and its on-shell counterterms.
// For summed squared amplitudes and widths, append aa, gg or za and optionally
// mh mw mz vev alpha alpha_s mt mb mc ms mu md me mmu mtau (masses in GeV).
// Zero fermion masses remove the corresponding terms. Internal widths vanish.
#include "higgs_decay.hpp"
#include "higgs_top.hpp"
#include "higgs_vector.hpp"
#include "model.hpp"
#include "sm_ew.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
void two_points(const hepcat::model& sm) {
    using namespace hepcat::sm_loop;
    const electroweak ew(sm);
    const auto& p=ew.inputs();
    const auto d=ew.on_shell();
    std::cout<<"Sewn electroweak two-point products, on-shell subtractions\n"
             <<"MW = "<<p.mw<<", MZ = "<<p.mz<<", Mh = "<<p.mh
             <<", scale = "<<p.scale<<" GeV. Inverse alpha = "<<1/p.alpha<<".\n"
             <<std::left<<std::setw(21)<<"Counterterm"<<std::right
             <<std::setw(18)<<"UV pole"<<std::setw(18)<<"IR pole"
             <<std::setw(18)<<"Finite part"<<'\n'<<std::setprecision(10);
    auto show=[](const char* label,ew_term a) {
        std::cout<<std::left<<std::setw(21)<<label<<std::right<<std::setw(18)<<(a.uv+0.L)
                 <<std::setw(18)<<(a.ir+0.L)<<std::setw(18)<<a.finite.real()<<'\n';
    };
    show("t (GeV^3)",d.tadpole);
    show("MW^2 (GeV^2)",d.mw2); show("MZ^2 (GeV^2)",d.mz2); show("Mh^2 (GeV^2)",d.mh2);
    show("Z_AA",d.aa); show("Z_AZ",d.az); show("Z_ZA",d.za);
    show("Z_ZZ",d.zz); show("Z_WW",d.ww); show("Z_hh",d.hh);
    show("e (relative)",d.charge); show("sin W (relative)",d.sine);
    show("cos W (relative)",d.cosine); show("v (relative)",d.vev);
    show("g (relative)",d.weak); show("g' (relative)",d.isospin_y);
    show("lambda (relative)",d.quartic);
}
} // namespace

int main(int argc, char** argv) {
    try {
        const bool amplitude = argc>2 && std::string(argv[argc-1])=="--amplitude";
        if (amplitude) --argc;
        if (argc != 2 && argc != 3 && argc != 18)
            throw std::invalid_argument("Usage: hepcat-sm-loop models [ew | aa|gg|za [mh mw mz vev alpha alpha_s mt mb mc ms mu md me mmu mtau] [--amplitude]]");
        const hepcat::model sm(argv[1], 1, "SM");
        if (argc==3 && std::string(argv[2])=="ew" && !amplitude) {
            two_points(sm);
            return 0;
        }
        if (argc>=3) {
            hepcat::sm_loop::higgs_inputs p;
            if (argc==18) {
                int i=3;
                for (auto field : {&p.mh,&p.mw,&p.mz,&p.vev,&p.alpha,&p.alpha_s,
                                   &p.mt,&p.mb,&p.mc,&p.ms,&p.mu,&p.md,&p.me,&p.mmu,&p.mtau}) {
                    std::size_t end;
                    const std::string token=argv[i++];
                    *field=std::stold(token,&end);
                    if (end!=token.size() || !std::isfinite(*field) || *field<0)
                        throw std::invalid_argument("Bad numeric argument: "+token);
                }
            }
            const auto decay=hepcat::sm_loop::higgs_decay(sm,p,argv[2]);
            std::cout << std::setprecision(18) << decay.squared << ' ' << decay.width;
            if (amplitude) std::cout << ' ' << decay.equal_helicity.real() << ' ' << decay.equal_helicity.imag();
            std::cout << '\n';
            return 0;
        }
        const long double mh = 125, mt = 173, mw = 80.4L;
        const unsigned order = 64;
        const auto top = hepcat::sm_loop::higgs_top(sm, mh, mt, order);
        const auto w = hepcat::sm_loop::higgs_vector(sm, mh, mw, order);
        const auto total = top.weighted + w.weighted;
        std::cout << std::setprecision(13)
                  << "h -> gamma gamma, top and W loops only\n"
                  << "Masses in GeV   h " << mh << "   top " << mt << "   W " << mw
                  << "\n\nForm factors (real, imaginary), common alpha/(2 pi v) stripped\n"
                  << "  Top, unit charge and color   " << top.form_factor
                  << "\n  Top, including color and charge " << top.weighted
                  << "\n  W                              " << w.weighted
                  << "\n  Coherent sum                   " << total
                  << "\n  Squared magnitude             " << std::norm(total)
                  << "\n\nW numerator after spin sums and cancellation of UV poles\n"
                  << "  Coefficient of J0             " << w.scalar_coefficient
                  << "\n  Coefficient of Jxy            " << w.moment_coefficient
                  << "\n  Large-invariant limit         " << w.large_s_limit << '\n';
    } catch (const std::exception& e) {
        std::cerr << "Higgs example failed. " << e.what() << '\n';
        return 1;
    }
}
