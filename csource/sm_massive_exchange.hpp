#pragma once
#include "model.hpp"
#include "reduce.hpp"

namespace hepcat::sm_loop::exchange_detail {
// Amputated projections before a pole insertion. Subtract only the real
// on-shell value. The longitudinal projection uses the same mass shift.
// No bare-field residue acts on the internal ends.
struct projection {
    Id photon,mixed,zt,zp,wt,wp,higgs;
};
projection closed_fermions(Algebra&,const model&,Id transfer);
projection closed_bosons(Algebra&,const model&,Id transfer);
} // namespace hepcat::sm_loop::exchange_detail
