#include "sm_pair_spinas.hpp"
#include "sm_pair_photon.hpp"
#include "sm_two_mass_photon.hpp"
#include "sm_symbolic_inputs.hpp"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>

namespace hepcat::sm_loop {
namespace {
using R=long double;

std::ofstream output(const std::filesystem::path& file) {
    std::ofstream out;
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.open(file);
    out.imbue(std::locale::classic());
    out<<std::scientific<<std::setprecision(std::numeric_limits<R>::max_digits10);
    return out;
}

void emit_pair(std::ostream& out,const std::string& beam,const std::string& field,
               const pair_photon_parameters<R>& k,const two_mass_parameters<R>* massive) {
    out<<R"(#pragma once
#include "sm_pair_spinas_kernel.hpp"

namespace pair_project {
)";
    out<<"inline constexpr char beam[]="<<std::quoted(beam)<<";\n"
       <<"inline constexpr char field[]="<<std::quoted(field)<<";\n"
       <<"inline constexpr bool charged="<<(k.beam_charge==0?"false":"true")<<";\n";
    out<<"using base=hepcat::sm_loop::"<<(massive?"two_mass_spinas":"pair_spinas")<<";\n";
    out<<R"(
// Snapshot of the constructive tree coefficients. Only s changes per event.
class pair : public base {
  public:
    pair():base()"<<(massive?"{{0,\n":"{0,\n");
    auto emit=[&](R x,const char* name){
        out<<"        ldouble("<<x<<"L), // "<<name<<'\n';
    };
    emit(k.m,"mass of the produced fermion");
    emit(k.mz2,"Z mass squared");
    emit(k.beam_charge,"incident photon coupling");
    emit(k.final_charge,"final photon coupling");
    emit(k.beam_left,"incident left Z coupling");
    emit(k.beam_right,"incident right Z coupling");
    emit(k.final_left,"final left Z coupling");
    emit(k.final_right,"final right Z coupling");
    emit(k.weight,"final color sum times initial spin average");
    if (massive) {
        out<<"    },\n";
        emit(massive->beam_mass,"incident lepton mass");
        emit(massive->mh2,"Higgs mass squared");
        emit(massive->beam_yukawa,"incident Higgs coupling");
        emit(massive->final_yukawa,"final Higgs coupling");
    }
    out<<R"(    }) {}
};
} // namespace pair_project
)";
}

void emit_photonic(std::ostream& out,const ew_inputs& in) {
    out<<R"cpp(#pragma once
#include "pair.hpp"
#include "sm_pair_virtual.hpp"

namespace pair_project {

// This is the photonic correction to the coherent photon, Z and Higgs
// tree. It excludes weak loops and vacuum polarization. The masses and
// chiral couplings come from the same snapshot as the SPINAS kernels.
class photonic : public pair {
    hepcat::sm_loop::two_mass_evaluator evaluator(long double energy2) const {
        check_energy(energy2);
        hepcat::sm_loop::two_mass_evaluator k{p_};
        k.s=energy2;
        return k;
    }

  public:
)cpp";
    out<<"    static constexpr long double scale="<<in.scale<<"L;\n";
    out<<R"cpp(
    // Spin-averaged interference at the current two-body event.
    hepcat::sm_loop::pair_virtual_result virtual_result(long double mu=scale) const {
        return hepcat::sm_loop::evaluate_pair_virtual(evaluator(s()),cosine(),mu);
    }
    long double virtual_amp2(long double mu=scale) const {
        return virtual_result(mu).virt.finite;
    }

    // Integrate in GeV^-2 at any allowed energy without changing the event.
    hepcat::sm_loop::pair_photonic_rate integrate(long double energy2,unsigned order=32,
                                                  long double mu=scale) const {
        return hepcat::sm_loop::integrate_photonic_pair(evaluator(energy2),mu,order);
    }
};
} // namespace pair_project
)cpp";
}

void emit_inputs(std::ostream& out,const ew_inputs& in) {
    out<<"inline hepcat::sm_loop::ew_inputs inputs() {\n    hepcat::sm_loop::ew_inputs in;\n";
    out<<"    in.mz="<<in.mz<<"L;\n    in.mw="<<in.mw<<"L;\n    in.mh="<<in.mh
       <<"L;\n    in.scale="<<in.scale<<"L;\n    in.alpha="<<in.alpha<<"L;\n    in.masses={";
    for (auto m:in.masses) out<<"\n        "<<m<<"L,";
    out<<"\n    };\n    return in;\n}\n";
}

void emit_closed(std::ostream& out,const ew_inputs& in) {
    out<<R"cpp(#pragma once
#include "pair_photonic.hpp"
#include "sm_pair_closed.hpp"
#include "sm_pair_weak_box.hpp"
#include "sm_pair_weak_vertex.hpp"
#include "sm_pair_boson_vertex.hpp"
#include "sm_pair_weak.hpp"
#include "sm_pair_nlo.hpp"
#include "sm_pair_gluon.hpp"
#include "sm_gluon_cut.hpp"
#include <optional>
#include "model.hpp"
#include <limits>

namespace pair_project {

)cpp";
    emit_inputs(out,in);
    out<<R"cpp(
// Fixed-order sum of the two corrections. The photonic rate already
// contains the Born term and the real photon integral.
struct photonic_and_closed_rate {
    hepcat::sm_loop::pair_photonic_rate photonic;
    long double closed;
    long double inclusive() const {return photonic.inclusive+closed;}
};

class photonic_and_closed : public photonic {
    hepcat::model sm_;
    hepcat::sm_loop::weak_pair weak_;
    std::optional<hepcat::sm_loop::pair_gluon> gluon_;

    hepcat::sm_loop::ew_inputs checked_inputs() const {
        const auto saved=inputs(),current=hepcat::sm_loop::model_ew_inputs(sm_);
        auto match=[](long double x,long double y) {
            // Allow round-off when the two builds have different precision.
            constexpr auto tolerance=64*std::numeric_limits<double>::epsilon();
            if (!std::isfinite(x) || !std::isfinite(y) ||
                std::abs(x-y)>tolerance*std::max(std::abs(x),std::abs(y)))
                throw std::invalid_argument("Model inputs differ from the saved SPINAS project. Regenerate the export.");
        };
        match(saved.alpha,current.alpha);
        match(saved.mz,current.mz);
        match(saved.mw,current.mw);
        match(saved.mh,current.mh);
        for (unsigned i=0;i<saved.masses.size();++i) match(saved.masses[i],current.masses[i]);

        // Validate the tree ends separately, since a model row can change
        // even when the numerical input table is unchanged.
        const auto s0=4*(p_.m*p_.m+p_.beam_mass*p_.beam_mass)+p_.mh2+p_.mz2;
        const auto k=hepcat::sm_loop::make_two_mass_photon(sm_,beam,field,s0,saved);
        match(p_.m,k.m);
        match(p_.beam_mass,k.beam_mass);
        match(p_.mz2,k.mz2);
        match(p_.mh2,k.mh2);
        match(p_.beam_charge,k.beam_charge);
        match(p_.final_charge,k.final_charge);
        match(p_.beam_left,k.beam_left);
        match(p_.beam_right,k.beam_right);
        match(p_.final_left,k.final_left);
        match(p_.final_right,k.final_right);
        match(p_.beam_yukawa,k.beam_yukawa);
        match(p_.final_yukawa,k.final_yukawa);
        match(p_.weight,k.weight);
        return saved;
    }

  public:
    explicit photonic_and_closed(const hepcat::model& sm)
        :sm_(sm),weak_(sm_,beam,field,checked_inputs()) {}

    // Fixed-event virtual amplitude. The weak part already contains
    // closed fermions, so the only other term is the open-line photon.
    hepcat::sm_loop::pair_nlo_result ew_result() const {
        return hepcat::sm_loop::evaluate_pair_nlo(weak_,s(),cosine());
    }

    // Additional virtual gluon for quark pairs only. Use the strong
    // coupling of the supplied model. No real gluon enters this result.
    hepcat::sm_loop::pair_gluon_result gluon() {
        if (!gluon_) gluon_.emplace(sm_,beam,field,inputs(),hepcat::sm_loop::model_alpha_s(sm_));
        return gluon_->evaluate(s(),cosine());
    }

    // energy2 in GeV^2, min_pair_mass in GeV, rates in GeV^-2.
    // Integrate the full angular range without changing the saved event.
    hepcat::sm_loop::pair_nlo_rate integrate_ew(long double energy2,unsigned order=32,
                                                long double min_pair_mass=0) const {
        check_energy(energy2);
        return hepcat::sm_loop::integrate_pair_nlo(weak_,energy2,order,min_pair_mass);
    }

    // Pointwise weak interference with the tree, including closed fermions.
    hepcat::sm_loop::weak_pair_result weak_result() const {
        return weak_.evaluate(s(),cosine());
    }

    // Keep the four-denominator contribution available separately.
    hepcat::sm_loop::weak_box_result weak_boxes() const {
        return weak_.boxes().evaluate(s(),cosine());
    }
    // Include terms from canceling either or both fermion links.
    hepcat::sm_loop::weak_product_result weak_products() const {
        return weak_.boxes().products(s(),cosine());
    }

    // One massive boson and two fermions in the loop. Keep these
    // unsubtracted amplitudes separate from the inclusive rate.
    hepcat::sm_loop::weak_vertex_result weak_vertices() const {
        return weak_.fermion_vertices().evaluate(s(),cosine());
    }

    // Two massive bosons and one fermion in the loop. The external
    // fermion pair can attach to either end of the neutral exchange.
    hepcat::sm_loop::boson_vertex_result boson_vertices() const {
        return weak_.boson_vertices().evaluate(s(),cosine());
    }

    hepcat::sm_loop::closed_pair_result closed_result() const {
        return weak_.closed().evaluate(s(),cosine());
    }
    long double closed_correction(long double energy2) const {
        return weak_.closed().integrate(energy2);
    }
    photonic_and_closed_rate integrate_photonic_and_closed(long double energy2,
                                                           unsigned order=32) const {
        return {integrate(energy2,order),closed_correction(energy2)};
    }
};
} // namespace pair_project
)cpp";
}

void emit_nlo(std::ostream& out,const ew_inputs& in) {
    out<<R"(#pragma once
#include "pair.hpp"
#include "sm_charged_pair.hpp"
#include "model.hpp"

namespace pair_project {
using namespace hepcat::sm_loop;

)";
    emit_inputs(out,in);
    out<<R"(
class nlo : public pair {
    hepcat::model sm_;
    massive_pair_formula formula_;
  public:
    explicit nlo(const hepcat::model& sm)
        :sm_(sm),formula_(sew_massive_pair(sm_,beam,field)) {}

    // Before averaging the incident spins. Access a specific complex
    // amplitude with virtual_result().helicity({-1,1,-1,1}).coefficient.
    massive_pair_result virtual_result(massive_current_options options={}) const {
        return evaluate_massive_pair(formula_,sm_,s(),cosine(),inputs(),options);
    }
    long double virtual_amp2(massive_current_options options={}) const {
        return virtual_result(options).finite/(charged?4:1);
    }

    // Natural units. For massless charged beams this is the hard
    // coefficient in MS-bar, before folding with the lepton distributions.
    auto integrate(long double energy2,unsigned order=32,long double muF=0,
                   massive_current_options options={}) const {
        if constexpr (charged) {
            charged_pair_options opt;
            opt.order=order;
            opt.factorization_scale=muF;
            opt.current=options;
            opt.interference=[this,energy2](long double x,long double y,long double z,long double phi) {
                return radiation(energy2,x,y,z,phi).interference;
            };
            return integrate_charged_pair(formula_,sm_,energy2,inputs(),opt);
        } else {
            return integrate_massive_pair(formula_,sm_,energy2,inputs(),order,options);
        }
    }
};
} // namespace pair_project
)";
}

void emit_example(std::ostream& out,bool massive) {
    out<<"#include \"pair.hpp\"\n";
    if (massive) out<<R"cpp(#ifdef PAIR_PHOTONIC
#include "pair_closed.hpp"
#include <optional>
#endif
)cpp";
    else out<<R"cpp(#ifdef PAIR_NLO
#include "pair_nlo.hpp"
#endif
)cpp";
    out<<R"cpp(#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

int main(int argc,char** argv) try {
)cpp";
    if (massive) out<<R"cpp(#ifdef PAIR_PHOTONIC
    const bool with_closed=argc>1 && std::string(argv[1])=="--with-closed";
    const bool boxes=argc>1 && std::string(argv[1])=="--weak-boxes";
    const bool products=argc>1 && std::string(argv[1])=="--weak-products";
    const bool vertices=argc>1 && std::string(argv[1])=="--weak-vertices";
    const bool bosons=argc>1 && std::string(argv[1])=="--boson-vertices";
    const bool combined=argc>1 && std::string(argv[1])=="--weak";
    const bool weak=combined || boxes || products || vertices || bosons;
    const bool ew=argc>1 && std::string(argv[1])=="--ew";
    const bool rate_ew=argc>1 && std::string(argv[1])=="--ew-rate";
    const bool gluon=argc>1 && std::string(argv[1])=="--gluon";
    const bool needs_model=with_closed || weak || ew || rate_ew || gluon;
    const int first=needs_model?3:1;
    if (rate_ew && (argc<3 || argc>6))
        throw std::invalid_argument("Usage: pair-run --ew-rate models [energy_GeV [order [min_pair_mass_GeV]]]");
    if ((ew || weak || gluon) && (argc<3 || argc>5))
        throw std::invalid_argument(std::string("Usage: pair-run ")+argv[1]+" models [energy_GeV [cosine]]");
    if (with_closed && (argc<3 || argc>6))
        throw std::invalid_argument("Usage: pair-run --with-closed models [energy_GeV [cosine [order]]]");
    if (!needs_model && argc>5)
        throw std::invalid_argument("Usage: pair-run [energy_GeV [cosine [order [mu_GeV]]]]");
    pair_project::photonic ordinary;
    std::optional<pair_project::photonic_and_closed> extended;
    if (needs_model) extended.emplace(hepcat::model(argv[2],1,"SM",4));
    pair_project::photonic& process=extended?*extended:ordinary;
#else
    constexpr int first=1;
    if (argc>3) throw std::invalid_argument("Usage: pair-run [energy_GeV [cosine]]");
    pair_project::pair process;
#endif
    auto number=[](const char* arg) {
        std::size_t used=0;
        const auto x=std::stold(arg,&used);
        if (arg[used] || !std::isfinite(x)) throw std::invalid_argument("Expected a finite number");
        return x;
    };
    const ldouble energy=argc>first?number(argv[first]):500;
#ifdef PAIR_PHOTONIC
    if (rate_ew) {
        if (!(energy>0)) throw std::invalid_argument("Expected positive energy");
        const auto n=argc>first+1?number(argv[first+1]):32;
        if (!(n>=1 && n<=std::numeric_limits<unsigned>::max() && std::floor(n)==n))
            throw std::invalid_argument("Expected a positive integer quadrature order");
        const auto cut=argc>first+2?number(argv[first+2]):0;
        const auto rate=extended->integrate_ew(energy*energy,unsigned(n),cut);
        const auto residual=rate.virt.single_pole+rate.real.single_pole;
        std::cout<<std::setprecision(16)
                 <<"Electroweak NLO, beam "<<pair_project::beam<<", final pair "<<pair_project::field
                 <<", energy "<<energy<<" GeV, scale "<<extended->scale<<" GeV\n"
                 <<"Full angular range, order "<<n<<", minimum pair mass "
                 <<std::max<long double>(2*process.mass(),cut)<<" GeV\n"
                 <<"Cross sections in pb\n";
        auto row=[](const char* name,long double value) {
            constexpr long double pb=389379338.L;
            std::cout<<std::left<<std::setw(36)<<name<<std::right<<std::setw(23)<<value*pb<<'\n';
        };
        row("Born",rate.born);
        row("Virtual photon, finite",rate.photonic.finite);
        row("Weak, including closed fermions",rate.weak);
        row("Real photon, finite",rate.real.finite);
        row("NLO electroweak",rate.inclusive);
        row("Residual double pole",rate.virt.double_pole+rate.real.double_pole);
        row("Residual single pole",residual);
        std::cout<<"The total includes the Born term once. No QCD or real weak bosons.\n";
        return 0;
    }
#endif
    const ldouble z=argc>first+1?number(argv[first+1]):0.3L;
)cpp";
    else out<<R"cpp(    if (argc>5) throw std::invalid_argument("Usage: pair-run [models [energy_GeV [cosine [order]]]]");
    const ldouble energy=argc>2?std::stold(argv[2]):500;
    const ldouble z=argc>3?std::stold(argv[3]):0.3L;
#ifdef PAIR_NLO
    pair_project::nlo process(hepcat::model(argc>1?argv[1]:"models",1,"SM",4));
#else
    pair_project::pair process;
#endif
)cpp";
    out<<R"cpp(    if (!(energy>0)) throw std::invalid_argument("Expected positive energy");
    const ldouble s=energy*energy;
    process.set_kinematics(s,z);
    std::cout<<std::setprecision(16)
             <<"Beam "<<pair_project::beam<<", final pair "<<pair_project::field
             <<", beam mass "<<process.beam_mass()<<" GeV, final mass "<<process.mass()<<" GeV"
             <<", energy "<<energy<<" GeV, cos(theta) "<<z<<'\n'
             <<"Born square                 "<<process.amp2()<<'\n';
#ifdef PAIR_PHOTONIC
    if (gluon) {
        const auto result=extended->gluon();
        std::cout<<"Virtual QCD interference for the final quark pair\n"
                 <<"  Single infrared pole       "<<result.virt.single_pole<<'\n'
                 <<"  Finite part                "<<result.virt.finite<<'\n'
                 <<"Real gluon emission is required for a finite cross section.\n";
        return 0;
    }
    if (ew) {
        const auto result=extended->ew_result();
        std::cout<<"Electroweak virtual interference, scale "<<extended->scale<<" GeV\n"
                 <<"Virtual photon, finite       "<<result.photonic.virt.finite<<'\n'
                 <<"Weak, including closed loops "<<result.weak.loop.finite.real()<<'\n'
                 <<"Double pole                  "<<result.virt.double_pole<<'\n'
                 <<"Single pole                  "<<result.virt.single_pole<<'\n'
                 <<"Virtual sum, finite          "<<result.virt.finite<<'\n'
                 <<"Use --ew-rate for the cross section including real photons.\n";
        return 0;
    }
    if (boxes) {
        const auto result=extended->weak_boxes();
        std::cout<<"Weak four-link interference with the Born amplitude\n"
                 <<"  Neutral                   "<<result.neutral.finite.real()<<'\n'
                 <<"  Charged                   "<<result.charged.finite.real()<<'\n'
                 <<"  Sum                       "<<result.loop.finite.real()<<'\n'
                 <<"The inclusive rate excludes this incomplete weak correction.\n";
        return 0;
    }
    if (combined || products || vertices || bosons) {
        const auto title=combined?"Combined weak correction":
                         bosons?"Weak vertices with two massive bosons and one fermion":
                         vertices?"Weak vertices with one massive boson and two fermions":
                                  "Weak products joining the two fermion lines";
        std::cout<<title
                 <<", interference with the Born amplitude\n"
                 <<"Scale "<<extended->scale<<" GeV\n"
                 <<std::left<<std::setw(30)<<(combined || bosons?"Contribution":"Fermion links canceled")
                 <<std::right<<std::setw(25)<<"UV pole"<<std::setw(25)<<"Finite part"<<'\n';
        auto row=[](const char* name,const hepcat::sm_loop::ct_value& term) {
            std::cout<<std::left<<std::setw(30)<<name<<std::right
                     <<std::setw(25)<<term.uv.real()<<std::setw(25)<<term.finite.real()<<'\n';
        };
        if (combined) {
            const auto result=extended->weak_result();
            row("Bosonic two-point + shifts",result.bosonic);
            row("External fields and masses",result.external);
            row("Two weak exchanges",result.boxes);
            row("Two-fermion vertices",result.fermion_vertex);
            row("Two-boson vertices",result.boson_vertex);
            row("Closed fermion loops",result.closed);
            row("Combined weak",result.loop);
            std::cout<<"IR pole of the sum          "<<result.loop.ir.real()<<'\n'
                     <<"Fixed-angle interference, including closed fermion loops once.\n"
                     <<"No real radiation, phase-space integration or QCD corrections.\n";
            return 0;
        }
        auto vertex_totals=[&](const auto& result) {
            row("Neutral, both vertices",result.neutral.total);
            row("Charged, both vertices",result.charged.total);
            row("Incident + outgoing",result.loop.total);
            row("Finite angular shift",result.loop.rational);
            row("Continued numerator",result.loop.continued);
        };
        if (bosons) {
            const auto result=extended->boson_vertices();
            auto sector=[&](const char* name,const hepcat::sm_loop::boson_vertex_terms& terms) {
                std::cout<<name<<'\n';
                row("  Dual projection",terms.projected);
                row("  Total",terms.total);
            };
            sector("Incident vertex",result.incident);
            sector("Outgoing vertex",result.outgoing);
            vertex_totals(result);
        } else if (vertices) {
            const auto result=extended->weak_vertices();
            auto sector=[&](const char* name,const hepcat::sm_loop::weak_vertex_terms& terms) {
                std::cout<<name<<'\n';
                row("  Neither",terms.projected);
                row("  Left",terms.first);
                row("  Right",terms.second);
                row("  Both",terms.both);
                row("  Total",terms.total);
            };
            sector("Incident vertex",result.incident);
            sector("Outgoing vertex",result.outgoing);
            vertex_totals(result);
        } else {
            const auto result=extended->weak_products();
            auto sector=[&](const char* name,const hepcat::sm_loop::weak_product_terms& terms) {
                std::cout<<name<<'\n';
                row("  Neither",terms.four);
                row("  Incoming",terms.upper);
                row("  Outgoing",terms.lower);
                row("  Both",terms.both);
                row("  Total",terms.total);
            };
            sector("Neutral",result.neutral);
            sector("Charged",result.charged);
            row("Neutral + charged",result.loop.total);
        }
        std::cout<<"The inclusive rate excludes this incomplete weak correction.\n";
        return 0;
    }
#endif
    const auto x=(s-4*process.mass()*process.mass())/8;
    const auto photon=process.radiation(s,x,x,0.2L,0.7L);
    std::cout<<"Real event, x = y = "<<x<<" GeV^2, beam cosine 0.2, azimuth 0.7 rad\n"
             <<"  Initial emission [GeV^-2] "<<photon.initial<<'\n'
             <<"  Final emission   [GeV^-2] "<<photon.final<<'\n'
             <<"  Interference     [GeV^-2] "<<photon.interference<<'\n'
             <<"  Coherent square  [GeV^-2] "<<photon.total<<'\n';
)cpp";
    if (massive) out<<R"cpp(#ifdef PAIR_PHOTONIC
    const auto mu=argc>first+3?std::stold(argv[first+3]):process.scale;
    const auto order=argc>first+2?std::stoul(argv[first+2]):32;
    const auto loop=process.virtual_result(mu);
    std::cout<<"Photonic correction to the photon, Z and Higgs tree, mu = "<<mu<<" GeV\n"
             <<"Photonic virtual interference (soft pole, finite)\n"
             <<loop.virt.single_pole<<"  "<<loop.virt.finite<<'\n';
    const auto sum=extended?extended->integrate_photonic_and_closed(s,order):
        pair_project::photonic_and_closed_rate{process.integrate(s,order,mu),0};
    const auto& rate=sum.photonic;
    std::cout<<"Born rate [GeV^-2]            "<<rate.born<<'\n'
             <<"Virtual finite [GeV^-2]       "<<rate.virt.finite<<'\n'
             <<"Real finite [GeV^-2]          "<<rate.real.finite<<'\n'
             <<"Born + photonic [GeV^-2]      "<<rate.inclusive<<'\n'
             <<"Residual soft pole [GeV^-2]   "<<rate.virt.single_pole+rate.real.single_pole<<'\n';
    if (extended) {
        std::cout<<"Closed-fermion interference   "<<extended->closed_result().loop.finite.real()<<'\n'
                 <<"Closed-fermion rate [GeV^-2]  "<<sum.closed<<'\n'
                 <<"Born + photonic + closed fermions [GeV^-2]  "<<sum.inclusive()<<'\n'
                 <<"Only the photonic and closed-fermion corrections are included.\n";
    } else {
        std::cout<<"Weak loops and vacuum polarization excluded.\n";
    }
#else
)cpp";
    else out<<R"cpp(#ifdef PAIR_NLO
    const auto loop=process.virtual_result();
    const long double avg=pair_project::charged?0.25L:1;
    std::cout<<"Virtual interference (double pole, single pole, finite)\n"
             <<avg*loop.double_pole<<"  "<<avg*loop.single_pole<<"  "<<avg*loop.finite<<'\n';
    const auto rate=process.integrate(s,argc>4?std::stoul(argv[4]):32);
    std::cout<<"Born rate [GeV^-2]          "<<rate.born<<'\n'
             <<"NLO rate  [GeV^-2]          "<<rate.inclusive<<'\n'
             <<"Residual double pole        "<<rate.virt.double_pole+rate.real.double_pole<<'\n'
             <<"Residual single pole        "<<rate.virt.single_pole+rate.real.single_pole<<'\n';
    if constexpr(pair_project::charged)
        std::cout<<"MS-bar hard coefficient at muF = sqrt(s), before lepton distributions.\n";
#else
)cpp";
    out<<R"cpp(    std::cout<<"Born and resolved real only. No inclusive NLO rate.\n";
)cpp";
    out<<R"cpp(#endif
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
)cpp";
}

constexpr auto build=R"cmake(cmake_minimum_required(VERSION 3.18)
project(pair_spinas LANGUAGES CXX)
set(SPINAS_ROOT "" CACHE PATH "SPINAS source directory")
set(HEPCAT_ROOT "" CACHE PATH "HEPCAT source directory")
set(HEPCAT_BUILD "" CACHE PATH "Optional HEPCAT build directory")
if(NOT EXISTS "${SPINAS_ROOT}/include/spinas.h")
    message(FATAL_ERROR "Set SPINAS_ROOT to the SPINAS source directory")
endif()
if(HEPCAT_BUILD)
    load_cache("${HEPCAT_BUILD}" READ_WITH_PREFIX hc_ CMAKE_HOME_DIRECTORY)
    get_filename_component(HEPCAT_ROOT "${hc_CMAKE_HOME_DIRECTORY}/.." ABSOLUTE)
endif()
if(NOT EXISTS "${HEPCAT_ROOT}/csource/sm_pair_spinas_kernel.hpp")
    message(FATAL_ERROR "Set HEPCAT_ROOT or HEPCAT_BUILD to the matching checkout or build")
endif()

# Compile only the SPINAS core. Keep the spinor and integral precision consistent.
file(GLOB spinas_sources CONFIGURE_DEPENDS "${SPINAS_ROOT}/source/*.cpp")
add_library(pair-core STATIC ${spinas_sources})
target_include_directories(pair-core PUBLIC "${SPINAS_ROOT}/include"
    "${HEPCAT_ROOT}/csource" "${CMAKE_CURRENT_SOURCE_DIR}")
target_compile_definitions(pair-core PUBLIC WITH_LONG_DOUBLE)
target_compile_features(pair-core PUBLIC cxx_std_17)
add_executable(pair-run run.cpp)
target_link_libraries(pair-run PRIVATE pair-core)
)cmake";

constexpr auto link_nlo=R"cmake(if(HEPCAT_BUILD)
    load_cache("${HEPCAT_BUILD}" READ_WITH_PREFIX hc_
        CMAKE_Fortran_COMPILER HEPCAT_SM_PAIR GMP_INCLUDE_DIR GMPXX_LIBRARY GMP_LIBRARY COLLIER_LIBRARY)
    if(NOT hc_HEPCAT_SM_PAIR)
        message(FATAL_ERROR "Build HEPCAT with HEPCAT_SM_PAIR=ON first")
    endif()
    set(CMAKE_Fortran_COMPILER "${hc_CMAKE_Fortran_COMPILER}")
    enable_language(Fortran)
    find_package(Threads REQUIRED)
    target_compile_definitions(pair-core PUBLIC ${pair_loop_definition})
    target_include_directories(pair-core SYSTEM PUBLIC "${hc_GMP_INCLUDE_DIR}")
    foreach(name sm_pair sm_loop loop_sewing reduce)
        find_library(lib_${name} NAMES hepcat_${name} HINTS "${HEPCAT_BUILD}" NO_DEFAULT_PATH REQUIRED)
        add_library(${name} UNKNOWN IMPORTED)
        set_target_properties(${name} PROPERTIES IMPORTED_LOCATION "${lib_${name}}")
        target_link_libraries(pair-core PUBLIC ${name})
    endforeach()
    add_library(collier UNKNOWN IMPORTED)
    set_target_properties(collier PROPERTIES IMPORTED_LOCATION "${hc_COLLIER_LIBRARY}")
    target_link_libraries(pair-core PUBLIC collier "${hc_GMPXX_LIBRARY}" "${hc_GMP_LIBRARY}"
        Threads::Threads ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
    target_link_directories(pair-core PUBLIC ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES})
endif()
)cmake";

// Pick an auxiliary open invariant only to evaluate the input couplings.
R open_point(const ew_inputs& in) {
    const R m=*std::max_element(in.masses.begin(),in.masses.end());
    return 4*m*m+in.mz*in.mz+in.mh*in.mh;
}

void write_project(const std::string& beam,const std::string& field,
                   const std::filesystem::path& directory,const ew_inputs& in,
                   const pair_photon_parameters<R>& k,const two_mass_parameters<R>* massive) {
    std::filesystem::create_directories(directory);
    if (std::filesystem::exists(directory/(massive?"pair_nlo.hpp":"pair_photonic.hpp")))
        throw std::runtime_error("Use distinct directories for the two choices of beam mass");
    auto born=output(directory/"pair.hpp");
    emit_pair(born,beam,field,k,massive);
    born.close();
    auto loop=output(directory/(massive?"pair_photonic.hpp":"pair_nlo.hpp"));
    if (massive) emit_photonic(loop,in);
    else emit_nlo(loop,in);
    loop.close();
    if (massive) {
        auto closed=output(directory/"pair_closed.hpp");
        emit_closed(closed,in);
        closed.close();
    }
    auto example=output(directory/"run.cpp");
    emit_example(example,massive);
    example.close();
    auto config=output(directory/"CMakeLists.txt");
    config<<build<<"set(pair_loop_definition "<<(massive?"PAIR_PHOTONIC":"PAIR_NLO")<<")\n"<<link_nlo;
    config.close();
}
} // namespace

void write_pair_spinas(const massive_pair_formula& formula,const model& sm,
                       const std::filesystem::path& directory,ew_inputs in) {
    const auto k=make_pair_photon(formula,sm,open_point(in),in);
    write_project(formula.beam,formula.field,directory,in,k,nullptr);
}

void write_pair_spinas(const model& sm,const std::string& beam,const std::string& field,
                       const std::filesystem::path& directory,ew_inputs in) {
    const auto& m=sm.particle(beam).mass;
    if (m=="0" || symbolic::bindings(sm,in).at(m)==0)
        return write_pair_spinas(sew_massive_pair(sm,beam,field),sm,directory,in);
    const auto k=make_two_mass_photon(sm,beam,field,open_point(in),in);
    write_project(beam,field,directory,in,k,&k);
}
} // namespace hepcat::sm_loop
