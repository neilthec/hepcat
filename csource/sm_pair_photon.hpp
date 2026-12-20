#pragma once
#include "sm_massive_pair.hpp"
#include "sm_pair_photon_kernel.hpp"

namespace hepcat::sm_loop {

// Massless lepton beams, massive distinct fermion pair and a real photon.
// Arguments are x=2 Q.k, y=2 B.k, z=cos(beam,photon) and beam azimuth
// (radians) from the Q,photon plane. The charge, color and spin weights
// are included. Cache this object outside the integration loop.
struct pair_photon_evaluator : pair_photon_parameters<long double> {
    using terms=pair_photon_terms<long double>;
    terms operator()(long double x,long double y,long double z,long double phi) const;
    // Multiply each square by (x+y)^2 (1-z^2) before evaluation.
    // Both collinear endpoints are regular, with no extrapolation.
    terms scaled(long double x,long double y,long double z,long double phi) const;
};
pair_photon_evaluator make_pair_photon(const massive_pair_formula&,const model&,
                                       long double s,ew_inputs);

// The same coherent squares before numerical evaluation. LoopS, LoopX,
// LoopY, LoopCosTheta and LoopPhi are the five independent real inputs.
pair_photon_terms<amp_expression> sew_pair_photon(const massive_pair_formula&,const model&);

} // namespace hepcat::sm_loop
