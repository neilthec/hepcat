#pragma once

#include "model.hpp"
#include "sm_ew.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>

namespace hepcat::sm_loop {

// One-loop MS-bar evolution. Alpha_s is continuous at each quark threshold.
// The finite OS -> MS-bar vertex conversion uses the HARD coupling.
struct yukawa_running {
    long double alpha, reference_scale;
    std::array<long double,3> thresholds; // c, b, t
    struct value { long double alpha, mass; };

    value evolve(long double a,long double m,long double from,long double to) const {
        if (!(a>0 && m>0 && from>=1 && to>=1 && thresholds[0]>=1 &&
              thresholds[1]>thresholds[0] && thresholds[2]>thresholds[1] &&
              std::isfinite(a+m+from+to+thresholds[2])))
            throw std::invalid_argument("Invalid running inputs or scale below 1 GeV");
        auto step=[&](long double stop) {
            if (stop==from) return;
            const int nf=3+int(std::upper_bound(thresholds.begin(),thresholds.end(),
                                                std::min(from,stop))-thresholds.begin());
            const auto b=33-2*nf;
            const auto ratio=1/(1+a*b*std::log(stop/from)/(6*std::acos(-1.L)));
            if (!(ratio>0 && std::isfinite(ratio)))
                throw std::domain_error("Running coupling outside perturbative domain");
            m*=std::pow(ratio,12.L/b);
            a*=ratio;
            from=stop;
        };
        for (auto t:thresholds) if (from<t && t<to) step(t);
        for (auto it=thresholds.rbegin();it!=thresholds.rend();++it)
            if (from>*it && *it>to) step(*it);
        step(to);
        return {a,m};
    }
    long double coupling(long double mu) const {
        return evolve(alpha,1,reference_scale,mu).alpha;
    }
    long double msbar(long double m,long double from,long double to) const {
        return evolve(coupling(from),m,from,to).mass;
    }
    static long double match(long double hard_alpha,long double mu,long double kinetic) {
        if (!(hard_alpha>0 && mu>0 && kinetic>0 && std::isfinite(hard_alpha+mu+kinetic)))
            throw std::invalid_argument("Invalid QCD Yukawa matching inputs");
        return hard_alpha/std::acos(-1.L)*(4.L/3+2*std::log(mu/kinetic));
    }
};

struct running_yukawas {
    struct entry {
        long double kinetic,ratio,delta; // delta multiplies each scalar end once
    };
    long double scale,alpha_s;
    std::map<std::string,entry> quarks;

    static running_yukawas at(const model& sm,long double mu) {
        const auto in=model_ew_inputs(sm);
        const auto pars=validation::model_parameters(sm);
        auto variable=[&](const std::string& name) {
            for (const auto& x:sm.variables()) if (x.name==name) {
                auto v=pars.at(sm.algebra().format(x.symbol));
                if (v.imag()==0 && v.real()>0 && std::isfinite(v.real())) return v.real();
            }
            throw std::invalid_argument("Missing positive mass input "+name);
        };
        const auto mc=variable("McMc"),mb=variable("MbMb"),mt=variable("Mtp");
        const yukawa_running rg{model_alpha_s(sm),in.mz,{mc,mb,mt}};
        running_yukawas y{mu,rg.coupling(mu),{}};
        for (const auto& p:sm.particles()) {
            if (p.spin2!=1 || p.color!=3) continue;
            const auto v=pars.at(p.mass);
            if (v.imag()!=0 || !(v.real()>0)) throw std::invalid_argument("Invalid quark mass");
            const long double m=v.real();
            long double start=2, mass=m; // light flavours at 2 GeV
            if (p.pdg==4) start=mass=mc;
            if (p.pdg==5) start=mass=mb;
            if (p.pdg==6) {
                start=mt;
                mass=mt*(1-yukawa_running::match(rg.coupling(mt),mt,mt));
            }
            y.quarks.emplace(p.name,entry{m,rg.msbar(mass,start,mu)/m,
                                           yukawa_running::match(rg.alpha,mu,m)});
        }
        return y;
    }

    // Both the QCD loop sewing and the real-emission sewing use this
    // view. Never rescale a propagator, a mass counterterm or an EW end.
    model vertices(const model& sm) const {
        std::vector<std::pair<std::size_t,double>> weights;
        for (std::size_t i=0;i<sm.vertices().size();++i) {
            const auto& legs=sm.vertices()[i].legs;
            if (legs.size()!=3 || legs[2]!="h") continue;
            const auto& p=sm.particle(legs[0]);
            if (p.spin2!=1 || p.color!=3 || p.antiname!=legs[1]) continue;
            const auto& q=quarks.at(p.name);
            if (!(q.ratio>0 && std::isfinite(q.ratio+q.delta)))
                throw std::invalid_argument("Invalid Yukawa vertex weight");
            weights.emplace_back(i,double(q.ratio));
        }
        if (weights.size()!=quarks.size()) throw std::invalid_argument("Incomplete scalar couplings");
        return sm.scaled_vertices(weights);
    }
};

struct yukawa_qcd_expression { amp_expression tree,qcd; };
// Dynamic spin selectors follow sew_boson_pair. Keep the separately
// finite EW correction in its original on-shell input convention.
yukawa_qcd_expression sew_boson_pair_qcd(const model&,const std::string& pair,
        const std::string& field,const running_yukawas&);
// One insertion, two allowed helicities. The unmodified EW term must
// still be interfered with its own on-shell tree.
yukawa_qcd_expression sew_scalar_decay_qcd(const model&,const std::string& field,
        int first,int second,const running_yukawas&);
} // namespace hepcat::sm_loop
