#ifndef HEPCAT_SM_SCATTERING_WEIGHT_H
#define HEPCAT_SM_SCATTERING_WEIGHT_H
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "inputs.h"

#ifdef __cplusplus
extern "C" {
#endif
double hepcat_gg_aa(const char*, const double*, double, double, const double*);
double hepcat_gg_za(const char*, const double*, double, double, const double*, double, double);
double hepcat_gg_zz(const char*, const double*, double, double, const double*, double, double, double);
double hepcat_gg_ww(const char*, const double*, double, double, const double*, double, double, double);
double hepcat_gg_hh(const char*, const double*, double, double, const double*, double, double, double);

static inline double averaged_amplitude(const double* p) {
#if defined(HC_GGAA)
    return hepcat_gg_aa(hc_models,p,hc_alpha,hc_alpha_s,hc_masses);
#elif defined(HC_GGZA)
    return hepcat_gg_za(hc_models,p,hc_alpha,hc_alpha_s,hc_masses,hc_mz,hc_mw);
#elif defined(HC_GGZZ)
    return hepcat_gg_zz(hc_models,p,hc_alpha,hc_alpha_s,hc_masses,hc_mz,hc_mw,hc_mh);
#elif defined(HC_GGWW)
    return hepcat_gg_ww(hc_models,p,hc_alpha,hc_alpha_s,hc_masses,hc_mz,hc_mw,hc_mh);
#elif defined(HC_GGHH)
    return hepcat_gg_hh(hc_models,p,hc_alpha,hc_alpha_s,hc_masses,hc_mz,hc_mw,hc_mh);
#else
#error "Missing HEPCAT scattering process"
#endif
}

// Four physical, positive-energy particles in beam order. Both programs
// integrate the labeled two-body phase space. The provider has averaged the
// incoming spins and colors, so apply only the final symmetry factor here.
static inline double event_weight(const double* p) {
    // Reconstruct the partonic CM angle from invariants. With equal
    // final masses the momentum is reduced by sqrt(1 - 4 m^2/s).
    double dot12 = p[0]*p[4] - p[1]*p[5] - p[2]*p[6] - p[3]*p[7];
    double dot14 = p[0]*p[12] - p[1]*p[13] - p[2]*p[14] - p[3]*p[15];
    const double sum = hc_m3+hc_m4, diff = hc_m3-hc_m4;
    const double offset = dot12 - sum*diff/2.;
    const double scale = sqrt((dot12-sum*sum/2.)*(dot12-diff*diff/2.));
    if (!(scale > 0.) || !isfinite(scale) || !isfinite(dot14)) {
        fprintf(stderr, "Invalid two-boson integration point\n");
        exit(EXIT_FAILURE);
    }
    if (fabs(offset - 2.*dot14) >= hc_cut*scale) return 0.;
    double result = averaged_amplitude(p);
    if (!isfinite(result) || result < 0.) {
        fprintf(stderr, "HEPCAT rejected the integration point\n");
        for(int i=0; i<16; ++i)
            fprintf(stderr, "%.17g%c", p[i], i%4==3 ? '\n' : ' ');
        exit(EXIT_FAILURE);
    }
    return hc_identical ? result/2. : result;
}

#ifdef __cplusplus
}
#endif
#endif
