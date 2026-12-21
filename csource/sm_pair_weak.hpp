#pragma once
#include "sm_pair_closed.hpp"
#include "sm_pair_weak_box.hpp"
#include "sm_pair_weak_vertex.hpp"
#include "sm_pair_boson_vertex.hpp"

namespace hepcat::sm_loop {

// Neutral annihilation of a lepton pair, including a chiral neutrino
// pair, into a distinct species without an exchange pairing. On-shell
// charge and masses. The extra photonic correction on the
// open lines and the QCD correction are separate.
struct weak_pair_expression {
    amp_expression born,bosonic,external,boxes,fermion_vertex,boson_vertex,closed,loop;
};
weak_pair_expression sew_pair_weak(const model&,const std::string& beam,const std::string& field,
                                   std::array<int,4> helicity);

// Evaluate an exported loop coefficient using its explicit moments.
// The Born expression is a tree and is returned in the finite slot.
ct_value evaluate_pair_weak(const amp_expression&,const model&,ew_inputs,
                            long double s,long double cosine);

// Signed amplitudes at fixed helicity. At the whole point the same
// members hold the spin and color sum of 2 B*V with the initial average.
template<class T> struct weak_pair_parts {
    long double born{};
    T bosonic,external,boxes,fermion_vertex,boson_vertex,closed,loop;
};
struct weak_pair_result : weak_pair_parts<ct_value> {
    using spin=weak_pair_parts<ct_value>;
    std::array<spin,16> amplitudes{};
    spin helicity(std::array<int,4>) const;
};
class weak_pair {
  public:
    weak_pair(const model&,const std::string& beam,const std::string& field,ew_inputs);
    weak_pair_result evaluate(long double s,long double cosine) const;
    two_mass_evaluator kinematics(long double s) const;
    long double scale() const;
    const closed_pair& closed() const;
    const weak_box_pair& boxes() const;
    const weak_vertex_pair& fermion_vertices() const;
    const boson_vertex_pair& boson_vertices() const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
} // namespace hepcat::sm_loop
