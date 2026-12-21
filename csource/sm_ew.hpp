#pragma once

#include <array>
#include <complex>
#include <vector>

namespace hepcat {
class model;
namespace sm_loop {

// Real pole masses in GeV. For nonzero charged masses alpha is the Thomson
// input. For each exactly massless charged flavor subtract Re Pi(MZ^2)
// instead of its singular zero-momentum charge contribution.
// The weak angle is fixed by the mass ratio and CKM is the identity.
struct ew_inputs {
    long double mz=91.188L,mw=80.41900244575616L,mh=125,scale=91.188L;
    long double alpha=1/132.507L;
    // t,b,c,s,u,d,e,mu,tau. Neutrinos are massless.
    std::array<long double,9> masses{173,4.7L,1.3L,.095L,.00216L,.0047L,.0005L,.105L,1.777L};
};

// Read the masses and electric coupling in this model scope. The default
// dimensional scale is the model Z mass, independent of any running-mass Q.
ew_inputs model_ew_inputs(const model&);
// Use the model's GG rather than a separate running-coupling input.
long double model_alpha_s(const model&);

enum class ew_channel { aa, az, zz, ww, hh };
enum class ew_sector { bosons, fermions, full };

// UV and IR each multiply 1/epsilon - gamma_E + log(4 pi).
// The logarithm of the scale is in finite, evaluated at s+i0.
struct ew_term {
    long double uv=0,ir=0;
    std::complex<long double> finite{};
};
struct ew_function {
    ew_term value, slope;  // derivative with respect to s, not energy
};
struct ew_self_energy {
    ew_function transverse; // for the Higgs this is the scalar self-energy
    ew_function parallel;   // T-s*C in sm_vacuum notation, i.e. -L
};

// Value-only projection at fixed invariant, including a finite threshold
// where the derivative of the two-point function does not exist.
struct ew_projection {
    ew_term transverse,parallel;
};

// The unprojected vector insertion in the two-spinor basis. The
// coefficient of the two momentum insertions is computed directly.
struct ew_vector_coefficients {
    ew_term transverse,dyad;
};

struct ew_constants {
    ew_term tadpole;                     // delta t = -T
    ew_term mw2,mz2,mh2;                 // mass-squared shifts
    ew_term aa,az,za,zz,ww,hh;           // fields, first letter is the bare field
    ew_term charge,sine,cosine,vev;      // relative shifts
    ew_term weak,isospin_y,quartic;      // relative shifts of g, g' and lambda
};

// Products of the open tree ends, continued after their spin sums.
// Scalar moments in D=4-2 epsilon. The vacuum is held fixed by delta t.
// The unsubtracted insertion excludes a separate one-point attachment.
class electroweak {
  public:
    explicit electroweak(const model& sm):electroweak(sm,model_ew_inputs(sm)) {}
    electroweak(const model&, ew_inputs);
    const ew_inputs& inputs() const { return in; }
    ew_self_energy self_energy(ew_channel,long double s,ew_sector=ew_sector::full) const;
    ew_projection fermion_values(ew_channel,long double s) const;
    ew_vector_coefficients vector_coefficients(ew_channel,long double s,
                                               ew_sector=ew_sector::full) const;
    ew_term one_point(ew_sector=ew_sector::full) const;
    ew_constants on_shell(ew_sector=ew_sector::full) const;
    ew_function renormalized(ew_channel,long double s,ew_sector=ew_sector::full) const;
  private:
    ew_inputs in;
    long double e{}, v{}, sw{}, cw{};
    std::array<long double,2> local_pair{}; // trace and crossed dyads, per order
    // Store only the integrated kernel's inputs after enumerating the cycles.
    struct boson_product {
        enum kind { scalar, trace, mixed, vectors, local_scalar, local_trace, local_vector };
        kind contraction;
        long double coefficient, a, b=0; // squared link masses
    };
    struct fermion_product {
        long double colors, m, n=0; // includes symmetry weight, masses unsquared
        long double l=0, r=0, l2=0, r2=0;
    };
    struct insertion {
        std::vector<boson_product> bosons;
        std::vector<fermion_product> fermions;
    };
    std::array<insertion,5> two;
    insertion one;
    ew_self_energy boson(ew_channel,long double,ew_term* dyad=nullptr) const;
    ew_self_energy fermion(ew_channel,long double,bool slopes=true,ew_term* dyad=nullptr) const;
};
} // namespace sm_loop
} // namespace hepcat
