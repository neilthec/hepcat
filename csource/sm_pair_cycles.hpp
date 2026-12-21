#pragma once
#include "loop_sewing.hpp"
#include "model.hpp"
#include <stdexcept>

namespace hepcat::sm_loop::pair_detail {

// Public single-pairing kernels must reject unaccounted exchange
// cycles. Ordered kernels are assembled coherently by their caller.
enum class pair_order { unique,direct,exchanged };

// Orient each proper cycle from the incident particle along its fermion
// line. A and B are the bosons at the two ends of that line. The two
// names passed to the lower line refer to the same links, in A,B order,
// expressed as interactions of the outgoing particle (not antiparticle).
template<class F>
void ordered_pair_cycles(const model& sm,const model_particle& f,const model_particle& left,
                         const model_particle& g,const model_particle& right,F visit,bool isolate) {
    loop_sewing::planner plan(sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    auto anti=[&](const std::string& n){return plan.conjugate(n);};
    plan.for_each_configuration({f.name,left.antiname,g.name,right.antiname},[&](const auto& config) {
        const auto& c=config.loop.corners;
        if (c.size()!=4 || config.loop.closed_fermion || config.loop.symmetry_divisor!=1)
            throw std::invalid_argument("Expected a simple cycle joining two open fermion lines");
        const int step=sm.particle(c[0].next).spin2==1?1:3;
        // With the external pairing ordered as (1,2)(3,4), a fermion
        // connecting leg one to leg four belongs to the exchanged term.
        if (c[step].leaves==8 && isolate) return true;
        if (c[step].leaves!=2)
            throw std::invalid_argument("A second fermion pairing requires an exchange amplitude");
        auto link=[&](unsigned i){return step==1?c[i].next:anti(c[3-i].next);};
        const bool crossed=c[2].leaves==4;
        const auto A=link(3),B=link(1);
        visit(sm.particle(link(0)),sm.particle(link(2)),A,B,
              crossed?A:anti(A),crossed?B:anti(B),crossed);
        return true;
    },opt);
}

template<class F>
void pair_cycles(const model& sm,const model_particle& f,const model_particle& g,F visit,
                 pair_order order=pair_order::unique) {
    const auto& left=order==pair_order::exchanged?g:f;
    const auto& right=order==pair_order::exchanged?f:g;
    ordered_pair_cycles(sm,f,left,g,right,visit,order!=pair_order::unique);
}
} // namespace hepcat::sm_loop::pair_detail
