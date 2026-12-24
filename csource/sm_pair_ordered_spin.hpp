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
        if (x.isolate && x.beam_order!=pairing::incident::pair) {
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
    // a(p) f(k) -> a(q) f(r), either line may carry an antiparticle.
    // Use the physical CM momenta directly. The exchanged invariant is
    // spacelike even though the total invariant for the box remains s.
    void neutral_transfer(const pairing& x) {
        using std::sqrt;
        using pair=std::array<S,2>;
        const auto& h=x.helicity;
        const auto s=k.s,m=k.m,z=spin.z,r=spin.root;
        const auto c=sqrt((1+z)/2),d=sqrt((1-z)/2);
        const S n=k.beam_mass;
        const bool chiral=x.sm.particle(x.beam).mass=="0";
        const auto K=chiral?(s-m*m)/(2*r):sqrt((s-(m+n)*(m+n))*(s-(m-n)*(m-n)))/(2*r);
        const S e=chiral?K:(s+n*n-m*m)/(2*r);
        const S w=sqrt(e+K),t=chiral?sqrt(r):sqrt((s+m*m-n*n)/(2*r)+K);
        spin.ki=spin.kf=K;
        spin.p={e+K,0,0,n*n/(e+K)};
        const typename virtual_spin<S>::matrix q{e+K*z,2*K*c*d,2*K*c*d,e-K*z};
        const auto total=spin.L;
        spin.L=spin.p-q;
        const bool anti=x.beam_order==pairing::incident::antiparticle;
        if (anti) {
            auto g=[&](int j){return j>0?pair{w,-n/w}:pair{n/w,-w};};
            spin.initial={n,g(h[0]),g(h[2]),h[0]>0?pair{0,1}:pair{-1,0},
                          h[2]>0?pair{-d,c}:pair{-c,-d}};
        } else {
            auto f=[&](int j){return j>0?pair{n/w,w}:pair{w,n/w};};
            spin.initial={n,f(h[2]),f(h[0]),h[2]>0?pair{c,d}:pair{-d,c},
                          h[0]>0?pair{1,0}:pair{0,1}};
        }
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
        // Momentum is oriented with the fermion column.
        if (anti) spin.p=S(-1)*q;
        spin.reverse_second=x.reverse_second!=anti;
        spin.incident_s=s;
        if (x.swap_daughters) {
            // Exchange both outgoing wave functions, retaining their
            // phases in the original frame. The two incoming spinors
            // and their angle convention are unchanged.
            if (x.beam!=x.field || anti==x.reverse_second)
                throw std::invalid_argument("Expected identical elastic fermions");
            if (anti) {
                std::swap(spin.initial.right,spin.final.right);
                std::swap(spin.initial.col,spin.final.col);
                std::swap(spin.p,spin.P);
                spin.L=spin.p-spin.P+spin.L;
            } else {
                std::swap(spin.initial.left,spin.final.left);
                std::swap(spin.initial.row,spin.final.row);
                spin.L=spin.p-spin.Q;
                spin.Q=q;
            }
            spin.z=-spin.z;
        }
        k.s=-2*K*K*(1-spin.z);
    }
    ordered_spin& operator=(const ordered_spin&)=delete;
};
} // namespace hepcat::sm_loop::pair_detail
