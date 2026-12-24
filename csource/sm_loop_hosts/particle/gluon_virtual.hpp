#pragma once
#include "host_virtual.hpp"
#include <algorithm>
#if defined(HC_GLUON_QUARK)
#include "gluon_quark.hpp"
#elif defined(HC_FOUR_GLUON)
#include "four_gluon.hpp"
#else
#error "A gluon beam project is required"
#endif

namespace hepcat::sm_loop {

// The array order is 12,13,14,23,24,34. The color generators already
// include crossing. The beam average is included once, the final-state
// symmetry factor belongs to the phase space.
inline host_virtual gluon_virtual(const hepcat::model& sm,long double roots,long double z) {
    host_virtual out;
#ifdef HC_GLUON_QUARK
    static gluon_quark_project::process p(sm,hc_key,hc_field);
#ifdef HC_BOSON_INVERSE
    z*=HC_BOSON_INVERSE;
#endif
    p.set_kinematics(roots*roots,z);
    const auto& event=p.result();
    const auto avg=event.sum();
    out.born=avg.tree.real();
    out.ew_finite=avg.ew.finite.real();
    out.ew_single=avg.ew.ir.real();
    out.ew_double=avg.ew.ir2.real();
    out.qcd_finite=avg.qcd.finite.real();
    out.qcd_single=avg.qcd.ir.real();
    out.qcd_double=avg.qcd.ir2.real();
    if (event.linear.begin()->second.size()==1) {
        // The open pair is in the adjoint. T3.T4=(CA-2 CF)/2.
        if (std::string(hc_key).find('_')!=std::string::npos) {
            // G q -> X q or X q -> G q. The quark pair is an octet.
            const bool initial=hc_key[0]=='G';
            out.color[initial?0:3]=out.color[initial?2:5]=-1.5L*out.born;
            out.color[4]=out.born/6;
        } else {
            const unsigned i=hc_key[0]=='G'?1:3;
            out.color[i]=out.color[i+1]=-1.5L*out.born;
            out.color[5]=out.born/6;
        }
    } else {
        // In (T^a T^b,T^b T^a), T1.T3 has matrix (-8,1;1,1) after
        // contraction with the color metric. The crossed insertion
        // interchanges the two orders. Close the other pairs by color
        // conservation. The singlet enters the loop interference above.
        long double t=0,u=0;
        for (const auto& h:event.linear) {
            const auto a=h.second.at(0).tree,b=h.second.at(1).tree;
            const auto overlap=2*std::real(std::conj(a)*b);
            t+=-8*std::norm(a)+overlap+std::norm(b);
            u+=std::norm(a)+overlap-8*std::norm(b);
        }
        const auto norm=event.beam_states?1.L/event.beam_states:4.L/(64*event.linear.size());
        t*=norm;
        u*=norm;
        const auto gg=-3*out.born-t-u,qq=-4*out.born/3-t-u;
        if (event.beam_states) {
            // The first tensor connects gluon 1 to the outgoing quark
            // or, by crossing, to the incoming antiquark.
            if (sm.particle(hc_field).name==hc_field) std::swap(t,u);
            out.color={t,gg,u,u,qq,t};
        } else out.color={gg,t,u,u,t,qq};
    }
#ifdef HC_BOSON_INVERSE
    const auto source=out.color;
    for (auto* a:{&out.born,&out.ew_single,&out.ew_double,&out.ew_finite,
                  &out.qcd_single,&out.qcd_double,&out.qcd_finite}) *a*=hc_virtual_ratio;
    unsigned index=0;
    for (unsigned i=0;i<4;++i) for (unsigned j=i+1;j<4;++j) {
        const auto a=std::min(hc_order[i],hc_order[j]),b=std::max(hc_order[i],hc_order[j]);
        out.color[index++]=hc_virtual_ratio*source[a*(7-a)/2+b-a-1];
    }
#endif
#else
    // Keep the symbolic tensors across phase-space points. At tree level
    // products of transverse contractions vanish for an odd number of
    // linear polarizations normal to the scattering plane. These slots
    // contribute neither a Born square nor a Born-loop interference.
    using namespace moment_detail;
    struct entry {
        std::string spin;
        unsigned color;
        prepared_tensor born,loop;
    };
    static const auto terms=[&] {
        std::vector<entry> result;
        for (char a:{'x','y'}) for (char b:{'x','y'})
            for (char c:{'t','y'}) for (char d:{'t','y'}) {
                const std::string spin{a,b,c,d};
                if (std::count(spin.begin(),spin.end(),'y')%2) continue;
                const auto f=sew_four_gluons(sm,spin);
                for (unsigned j=0;j<3;++j)
                    result.push_back({spin,j,prepared_tensor(f[j].born),prepared_tensor(f[j].loop)});
            }
        return result;
    }();
    tensor_event event(sm,model_ew_inputs(sm),roots*roots,z,model_alpha_s(sm));
    four_gluon_point point;
    ew_term shift{};
    shift.uv=1;
    for (const auto& t:terms) {
        auto& row=point.linear[t.spin];
        row.born[t.color]=event.evaluate(t.born).finite;
        const auto v=event.evaluate_laurent(t.loop,{{"DeltaUV",shift}});
        if (std::abs(v.uv)>1.e-9L*(1+std::abs(v.finite)))
            throw std::runtime_error("Uncancelled UV pole in gluon trace");
        row.ir2[t.color]=v.ir2;
        row.ir[t.color]=v.ir;
        row.loop[t.color]=v.finite;
    }
    const auto avg=four_gluon_project::process(point).average();
    out.born=avg.born;
    out.qcd_finite=avg.loop.real();
    out.qcd_single=avg.ir.real();
    out.qcd_double=avg.ir2.real();
    // The three four-gluon partial amplitudes are proportional to t,s,u.
    // T_i.T_j gives -CA/2 for the two adjacent orderings in the spin sum.
    const auto t=(1-z)/2,u=(1+z)/2,n=-1.5L*out.born/(1+t*t+u*u);
    const auto c12=n*(t*t+u*u),c13=n*(1+u*u),c14=n*(1+t*t);
    out.color={c12,c13,c14,c14,c13,c12};
#endif
    return out;
}
} // namespace hepcat::sm_loop
