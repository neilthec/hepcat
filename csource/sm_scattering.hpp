#pragma once

#include "model.hpp"
#include "qed_nlo_matrix.hpp"
#include <array>
#include <complex>
#include <string>
#include <vector>

namespace hepcat::sm_loop {

// One closed quark line, two gluons, photons and up to two Z bosons,
// or a W+ W- or hh pair. Incoming particles first, W+ precedes W-.
// The masses are t,b,c,s,u,d. A zero mass is a massless quark, not an
// omitted flavor. The color structure of each amplitude is delta^{ab}.
struct vector_scattering {
    using masses = std::array<double,6>;
    struct result {
        std::vector<std::complex<double>> helicities;
        std::vector<std::complex<double>> scalar_exchange; // included in helicities
        double averaged = 0; // No identical-particle factor or flux.
    };
    explicit vector_scattering(const model& sm);
    vector_scattering(const model& sm,double mz);
    vector_scattering(const model& sm,double mz,double mw);
    vector_scattering(const model& sm,double mz,double mw,double mh);
    result evaluate(const std::string& labels, const qed_nlo::event& momenta,
                    double alpha, double alpha_s, const masses& m,
                    bool alternate=false) const;
  private:
    masses photon{}, gluon{}, vector_z{}, axial_z{};
    double mz_,mw_,mh_;
    model sm_;
};
} // namespace hepcat::sm_loop

// Physical momenta packed as E,px,py,pz. Helicity output has 16 entries,
// color summed in physical order from ---- to ++++. Errors give NaN or -1.
extern "C" double hepcat_gg_aa(const char*,const double*,double,double,const double*);
extern "C" int hepcat_gg_aa_helicities(const char*,const double*,double,double,
                                       const double*,double*);

// The Z is the first outgoing momentum. No identical-particle factor.
extern "C" double hepcat_gg_za(const char*,const double*,double,double,const double*,
                               double mz,double mw);
extern "C" int hepcat_gg_za_helicities(const char*,const double*,double,double,
                                      const double*,double mz,double mw,double*);

extern "C" double hepcat_gg_zz(const char*,const double*,double,double,const double*,
                               double mz,double mw,double mh);
extern "C" int hepcat_gg_zz_helicities(const char*,const double*,double,double,
                                      const double*,double mz,double mw,double mh,double*);

extern "C" double hepcat_gg_ww(const char*,const double*,double,double,const double*,
                               double mz,double mw,double mh);
extern "C" int hepcat_gg_ww_helicities(const char*,const double*,double,double,
                                      const double*,double mz,double mw,double mh,double*);

extern "C" double hepcat_gg_hh(const char*,const double*,double,double,const double*,
                               double mz,double mw,double mh);
extern "C" int hepcat_gg_hh_helicities(const char*,const double*,double,double,
                                      const double*,double mz,double mw,double mh,double*);
