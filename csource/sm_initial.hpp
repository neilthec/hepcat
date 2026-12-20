#pragma once
#include "sm_dipoles.hpp"

namespace hepcat::sm_loop::initial {
using dipoles::complex;
using dipoles::dyad;
using dipoles::leg;
using dipoles::parton;
using dipoles::real;

// Positive-energy dyads for all legs. The first 'beams' colored legs are
// incoming. Include every uncolored outgoing leg in the recoil, even if massive.
struct event {
    std::vector<leg> colored;
    unsigned beams;
    std::vector<dyad> colorless;
};

enum class topology { initial_initial, initial_final, final_initial, final_final };
// For an incoming emitter, the two letters denote the real beam and the
// reduced beam respectively. For a final emitter, the pair denotes daughters.
enum class transition { qq, qg, gq, gg };
struct channel {
    topology kind;
    transition type;
    unsigned i,j,k; // original emitter, emitted leg, spectator
    unsigned ii,kk; // parent and spectator in reduced.colored
    event reduced;
    dipoles::mapping momenta; // use with dipoles::linear_color
    real x,r; // incoming momentum fraction and 1-x, kept separately
};

// Evaluator supplies the signed <T_ii.T_kk> and (for gluon parents) its
// projection onto momenta.polarization, including the reduced Born initial
// spin and color averages. No phase-space symmetry factors are included.
using born_evaluator = std::function<dipoles::correlations(const channel&)>;
real subtractor(const event&, real alpha_s, const born_evaluator&, unsigned nc=3);
real local(const channel&, real alpha_s, const dipoles::correlations&, unsigned nc=3);
amp_expression local_formula(topology,transition,unsigned nc=3);

// MSbar insertion in units of alpha_s/(2 pi). P, Kbar, Ktilde and the
// diagonal final-state correlation distribution live on the unit interval.
template<typename T> struct distribution { T regular,plus,delta; };
template<typename T> struct kernels {
    distribution<T> splitting,kbar,ktilde,final;
};
kernels<real> pdf_kernels(transition,real x,unsigned nf=5,unsigned nc=3);
kernels<amp_expression> pdf_formula(transition,unsigned nf=5,unsigned nc=3);

// Pair invariants are absolute, evaluated AFTER the incoming rescaling.
// Indices refer to the reduced Born legs. Use dipoles::integrated for I.
struct weights { real born,other_beam,final,scale; };
weights pdf_weights(const std::vector<parton>&,unsigned beams,unsigned emitter,
                    const std::vector<dipoles::pair>&,real born,real muF2,
                    unsigned nf=5,unsigned nc=3);
// Integrate dx from 0 to 1. Include all flux, Jacobian, PDF and measurement
// factors in the weights at x and 1. Use zero weights below threshold.
real convolution(const kernels<real>&,weights at_x,weights at_one);
} // namespace hepcat::sm_loop::initial
