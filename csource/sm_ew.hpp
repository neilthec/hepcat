#pragma once

#include <array>
#include <complex>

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
    explicit electroweak(const model&, ew_inputs = {});
    const ew_inputs& inputs() const { return in; }
    ew_self_energy self_energy(ew_channel,long double s,ew_sector=ew_sector::full) const;
    ew_term one_point(ew_sector=ew_sector::full) const;
    ew_constants on_shell(ew_sector=ew_sector::full) const;
    ew_function renormalized(ew_channel,long double s,ew_sector=ew_sector::full) const;
  private:
    ew_inputs in;
    long double e{}, v{}, sw{}, cw{}, g{}, gz{}, hhh{}, hhhh{};
    std::array<long double,2> local_pair{}; // trace and crossed dyads, per order
    std::array<long double,6> charged{};
    std::array<long double,3> neutral{};
    std::array<long double,9> charge{}, vector_z{}, axial_z{};
    ew_self_energy boson(ew_channel,long double) const;
    ew_self_energy fermion(ew_channel,long double) const;
};
} // namespace sm_loop
} // namespace hepcat
