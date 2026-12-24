#pragma once
#include "sm_pair_ordered.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_virtual_spin.hpp"

namespace hepcat::sm_loop::pair_detail {
// Build all physical external wave functions before crossing. A
// spacelike current requires no analytic continuation of external
// helicities or square roots. Only its invariant and momentum change.
struct ordered_spin {
    using S=photon_detail::scalar;
    two_mass_parameters<S> k;
    virtual_spin<S> spin;
    ordered_spin(const pairing& x,Algebra& a)
        :k(weak_inputs(x.sm,x.beam,x.field,a,S(a,a.atom("LoopS")),
                       [&](Id i){return S(a,i);},x.isolate)),
         spin(k,S(a,a.atom("LoopCosTheta")),x.helicity) {
        if (!x.exchange_rows) return;
        if (x.isolate && x.sm.particle(x.beam).mass=="0" && x.sm.particle(x.field).mass!="0") {
            neutral_transfer(x);
            return;
        }
        if (!x.isolate || (x.beam!=x.field &&
            (x.sm.particle(x.beam).mass!="0" || x.sm.particle(x.field).mass!="0")))
            throw std::invalid_argument("Expected one ordered elastic current");
        std::swap(spin.initial.left,spin.final.left);
        std::swap(spin.initial.row,spin.final.row);
        const auto incident=spin.L;
        spin.L=spin.p-spin.Q;
        spin.Q=spin.p-incident;
        // In the scattering plane all external columns are real.
        // Reverse the second neutral line by moving each endpoint to
        // the other side of the contraction and reversing its momentum.
        // The surviving chiral components on both ends are identical.
        if (x.reverse_second) {
            std::swap(spin.final.row,spin.final.col);
            std::swap(spin.Q,spin.P);
            spin.Q=S(-1)*spin.Q;
            spin.P=S(-1)*spin.P;
            spin.reverse_second=true;
        }
        if (x.swap_daughters) {
            std::swap(spin.initial.row,spin.final.row);
            const auto transfer=spin.L;
            spin.L=spin.p-spin.Q;
            spin.Q=spin.p-transfer;
            spin.z=-spin.z;
        }
        spin.spacelike_pair=true;
        spin.incident_s=k.s;
        k.s=-2*spin.ki*spin.kf*(1-spin.z);
    }
    ordered_spin(const ordered_spin&)=delete;

private:
    // nu(p) f(k) -> nu(q) f(r), or an antiparticle on the massive line.
    // Use the physical CM momenta directly. The exchanged invariant is
    // spacelike even though the total invariant for the box remains s.
    void neutral_transfer(const pairing& x) {
        using std::sqrt;
        using pair=std::array<S,2>;
        const auto& h=x.helicity;
        const auto s=k.s,m=k.m,z=spin.z,r=spin.root;
        const auto c=sqrt((1+z)/2),d=sqrt((1-z)/2);
        const auto K=(s-m*m)/(2*r);
        const S w=sqrt(2*K),t=sqrt(r);
        spin.ki=spin.kf=K;
        spin.p={2*K,0,0,0};
        const typename virtual_spin<S>::matrix q{K*(1+z),2*K*c*d,2*K*c*d,K*(1-z)};
        const auto total=spin.L;
        spin.L=spin.p-q;
        spin.initial={0,{w,0},{w,0},{-d,c},{0,1}};
        if (x.reverse_second) {
            // Incoming particle column, outgoing particle row.
            auto f=[&](int j){return j>0?pair{m/t,t}:pair{t,m/t};};
            spin.Q=total-q;
            spin.P=total-spin.p;
            spin.final={m,f(h[3]),f(h[1]),h[3]>0?pair{-d,c}:pair{-c,-d},
                        h[1]>0?pair{0,1}:pair{-1,0}};
        } else {
            // Incoming antiparticle row, outgoing antiparticle column.
            auto g=[&](int j){return j>0?pair{t,-m/t}:pair{m/t,-t};};
            spin.Q=spin.p-total;
            spin.P=q-total;
            spin.final={m,g(h[1]),g(h[3]),h[1]>0?pair{1,0}:pair{0,1},
                        h[3]>0?pair{c,d}:pair{-d,c}};
        }
        spin.spacelike_pair=true;
        // For an antineutrino the incoming state supplies the row,
        // not the column. The left-chiral coupling does not change.
        const bool anti=h[0]>0;
        if (anti) {
            std::swap(spin.initial.row,spin.initial.col);
            spin.p=S(-1)*q;
        }
        spin.reverse_second=x.reverse_second!=anti;
        spin.incident_s=s;
        k.s=-2*K*K*(1-z);
    }
    ordered_spin& operator=(const ordered_spin&)=delete;
};
} // namespace hepcat::sm_loop::pair_detail
