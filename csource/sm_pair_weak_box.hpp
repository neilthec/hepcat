#pragma once
#include "sm_counterterms.hpp"
#include "sm_two_mass_photon.hpp"
#include <memory>

namespace hepcat::sm_loop {

// The part of the massive weak correction retaining both fermion links.
// Use the same separation of inverse-link terms in the lower-point
// corrections before forming a physical weak amplitude.
struct weak_box_expression {
    amp_expression born,neutral,charged,loop;
};
weak_box_expression sew_pair_weak_boxes(const model&,const std::string& beam,
                                        const std::string& field,std::array<int,4> helicity);

struct weak_box_result {
    // Spin-averaged Born square and 2 Re(B*V), including final colors.
    long double born{};
    ct_value neutral,charged,loop;
    struct spin {
        long double born{};
        ct_value neutral,charged,loop;
    };
    std::array<spin,16> amplitudes{};
    // Signed amplitudes, physical incoming pair followed by outgoing pair.
    spin helicity(std::array<int,4>) const;
};

// upper and lower name the canceled fermion denominator, incident
// and outgoing respectively. Both massive boson denominators survive.
template<class T> struct weak_pieces {
    T four,upper,lower,both,total;
};
using weak_product_terms=weak_pieces<ct_value>;
struct weak_product_expression {
    amp_expression born;
    weak_pieces<amp_expression> neutral,charged,loop;
};
weak_product_expression sew_pair_weak_products(const model&,const std::string& beam,
                                               const std::string& field,std::array<int,4> helicity);

struct weak_product_result {
    // 2 B*V averaged over incident spins and summed over final spins and colors.
    // The imaginary component diagnoses cuts.
    // These unsubtracted products contain UV poles and are not a rate.
    long double born{};
    weak_product_terms neutral,charged,loop;
    struct spin {
        long double born{};
        weak_product_terms neutral,charged,loop;
    };
    std::array<spin,16> amplitudes{};
    spin helicity(std::array<int,4>) const;
};

// Numerical evaluation uses the optional SM pair integral library.
// No photonic or closed-loop correction is included here.
class weak_box_pair {
  public:
    weak_box_pair(const model&,const std::string& beam,const std::string& field,ew_inputs);
    weak_box_result evaluate(long double s,long double cosine) const;
    weak_product_result products(long double s,long double cosine) const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
} // namespace hepcat::sm_loop
