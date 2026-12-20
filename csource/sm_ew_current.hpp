#pragma once

#include "sm_counterterms.hpp"
#include <array>

namespace hepcat::sm_loop {

// The real square is unintegrated (s13,s23 positive). The three
// Laurent coefficients include integration over the full photon
// phase space and are in the units of the virtual interference.
struct radiative_formula {
    std::string field,partner,boson;
    amp_expression square, double_pole, single_pole, finite;
};
struct integrated_photon { long double double_pole,single_pole,finite; };
radiative_formula sew_radiative_current(const model&,const std::string& field,
                                       const std::string& partner,const std::string& boson);
long double radiative_square(const radiative_formula&,const model&,ew_inputs,
                             long double s13,long double s23);
integrated_photon integrate_photon(const radiative_formula&,const model&,ew_inputs);

// The two independent transverse chiral spinor ends of an on-shell
// neutral current. External fermion masses are zero. The partner mass
// on a charged link is independent. Couplings include the electric charge.
struct neutral_end {
    amp_expression tree, vertex, counterterm;
    // Abelian massless exchange, including its own external field shift.
    amp_expression photon_double, photon_single, photon_finite;
};
struct neutral_formula {
    std::string field;
    neutral_end left,right;
    unsigned fermion_insertions,vector_insertions;
    std::string boson="Z";
};
neutral_formula sew_neutral_current(const model&,const std::string& field);

// The weak term includes external fields and neutral mixing. The
// electromagnetic term includes the timelike phase and both IR poles.
struct neutral_result {
    struct end {
        ct_value weak; // tree, ultraviolet pole, infrared pole, finite part
        std::complex<long double> photon_double,photon_single,photon_finite;
    };
    end left,right;
    long double born, double_pole, single_pole, finite; // 2 Re(B*V), including couplings
    long double born_width, inclusive_width;
    integrated_photon real;
};
// Zero widths and diagonal mixing. The charge subtraction follows
// electroweak::on_shell, including its massless-flavor prescription.
neutral_result evaluate_neutral_current(const neutral_formula&,const model&,ew_inputs);


// Both charged-current daughters are massless, with diagonal mixing.
// field and partner are particle names, not antiparticles. The label
// on the vector is all incoming, e.g. {"ne","e","W-"}.
struct charged_formula {
    std::string field,partner,boson;
    amp_expression tree,vertex,counterterm;
    unsigned fermion_insertions,vector_insertions;
};
charged_formula sew_charged_current(const model&,const std::string& field,
                                     const std::string& partner,const std::string& boson);
struct charged_result {
    ct_value left;
    std::complex<long double> double_coefficient;
    long double born,double_pole,single_pole,finite;
    long double born_width,inclusive_width;
    integrated_photon real;
};
charged_result evaluate_charged_current(const charged_formula&,const model&,ew_inputs);
} // namespace hepcat::sm_loop
