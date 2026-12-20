#pragma once

#include "sewing_model.hpp"
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace hepcat::loop_sewing {

using mask = std::uint64_t;
using species = std::vector<std::string>;

// Keys point back into planner::blocks(). A row family describes one
// interaction with open polarization slots, not one copy per helicity.
struct interaction {
    species ports;  // sorted, all incoming, with internal helicity partners identified
    std::vector<std::size_t> rows;
    std::vector<species> open_contacts;
    std::string adjoint_contact;
};

struct current;
struct join {
    const interaction* block;
    std::vector<const current*> children;  // in order of first external label
};

struct current {
    mask leaves;             // bit i corresponds to the original input legs[i]
    std::string field;       // exact external label or free internal species
    std::vector<join> terms; // empty for a single external leg
};

struct corner {
    mask leaves;
    std::string next;        // enters the following corner, conjugate enters this one
    join attachment;         // one (cubic) or two (quartic) independent currents
    mask shift = 0;          // next carries ell + sum(p_i for i in shift), last shift is zero
};

struct cycle {
    std::vector<corner> corners; // starts at the corner containing bit zero
    unsigned symmetry_divisor = 1;
    bool closed_fermion = false;
};

struct configuration {
    const cycle& loop;
    // One term per composite current. Parents precede children, so a reverse
    // traversal evaluates the sewn branches from their external spinors.
    std::vector<std::pair<const current*, const join*>> branches;
    std::vector<std::pair<unsigned, unsigned>> endpoints; // zero-based fermion, antifermion
    int exchange_sign = 1;
    int sign() const { return loop.closed_fermion ? -exchange_sign : exchange_sign; }
};

struct options {
    bool amputate_external = true; // remove self-energy insertions on external legs for n >= 3
    bool include_one_point_insertions = false; // always keep the actual one-point function
    bool proper_only = false;     // every branch is a single external leg
};

// Read only the local blocks of the constructive tree sewing model. No
// factorization catalog, scattering target or reference engine is required.
class planner {
  public:
    explicit planner(const model&);
    explicit planner(const sewing_model&);
    const generation::matched_vertices& blocks() const;
    const std::vector<interaction>& interactions() const;
    // Names for matching a current to a port, or to the opposite end of a link.
    const std::string& internal_field(const std::string&) const;
    const std::string& conjugate(const std::string&) const;

    // Each callback sees a borrowed view that expires on return. Return false
    // to stop. The result is true only when the traversal has finished.
    bool for_each_cycle(const species& legs, const std::function<bool(const cycle&)>&,
                        options = {}) const;
    bool for_each_configuration(const species& legs,
                        const std::function<bool(const configuration&)>&, options = {}) const;

  private:
    struct index;
    std::shared_ptr<const index> data_;
};

} // namespace hepcat::loop_sewing
