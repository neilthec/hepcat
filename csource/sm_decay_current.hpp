#pragma once
#include "sm_decay_selection.hpp"
#include "sm_massive_current.hpp"
#include <array>
#include <utility>

namespace hepcat::sm_loop {

// Physical labels in the order parent, outgoing fermion, outgoing
// antifermion. For a decaying fermion put its daughter vector last.
// The massless neutrino pair uses the separate neutral-current API.
std::vector<std::array<std::string,3>> decay_current_channels(const model&);

struct decay_current_formula {
    std::string parent, first, second;
    massive_current_formula ew;
    std::optional<open_line> qcd;
    bool crossed, conjugated;
    std::vector<decay_spin> states;
};
decay_current_formula sew_decay_current(const model&,const std::string& parent,
                                        const std::string& first,const std::string& second);

// Rest frame with the first daughter along +z. Both daughter labels are
// twice the physical helicity, including the transverse vector values +/-2.
// EW and QCD are the separate one-loop corrections, without Born terms.
struct decay_current_expression { amp_expression born, ew, qcd; };
decay_current_expression decay_current_helicity(const decay_current_formula&,const model&,
                                                int first,int second);

struct decay_current_spin {
    int first, second;
    ct_value ew, qcd; // EW.tree holds the common Born term, QCD.tree is zero
    long double weight;
};
struct decay_current_result {
    std::vector<decay_current_spin> helicities;
    // Color sum and parent spin and color average. Pole and finite columns
    // are interferences. No decay flux, phase space or real radiation.
    long double born=0, ew_pole=0, ew_finite=0, qcd_pole=0, qcd_finite=0;
};
decay_current_result evaluate_decay_current(const decay_current_formula&,const model&);
decay_current_result evaluate_decay_current(const decay_current_formula&,const model&,
                                            ew_inputs,long double alpha_s,massive_current_options={});

namespace decay_current_detail {
// The same algebra acts on numeric Laurent series and on exact expressions.
// f and g are the large components of the two spinors. Taking the small
// component as mass/large keeps a zero mass exactly zero.
template<class X> struct rest_frame {
    bool scalar, crossed;
    X m, M, V, k, f, g, vector_energy, root_two;

    // Internally h is twice the fermion helicity. j is twice the
    // antifermion helicity for a pair and the ordinary W spin if crossed.
    template<class T> T project(int h,int j,T L,T R,T Lp,T Rp) const {
        const X l=h<0?f:m/f, r=h<0?m/f:f;
        const X u=crossed?g:j>0?g:M/g;
        const X v=crossed?g:j>0?-M/g:-g;
        if (scalar) return h==j ? r*u*L+l*v*R : T{};
        const auto a=l*u*L, b=r*v*R;
        const auto t=r*u*Lp+l*v*Rp;
        if (crossed) {
            if (j==0) return (k*(a+b+M*t)-h*vector_energy*(a-b))/V;
            return j==h ? root_two*(a-b) : T{};
        }
        return h==j ? h*(a-b)-k*t : root_two*(a-b);
    }
};

// Recombine the vector and axial terms in a chiral spinor basis. The
// diagonal photon and the color-singlet QCD exchange have identical slots.
template<class Line,class Parameter,class Series>
auto attach(const Line& line,bool right,Parameter parameter,Series series) {
    const auto factor=parameter(line.loop_factor);
    const auto vector=parameter(line.primary_coupling);
    const auto axial=(right?-1:1)*parameter(line.axial_coupling);
    auto term=[&](const auto& x,const auto& y) {
        return factor*(vector*series(x)+axial*series(y));
    };
    return std::make_pair(term(line.primary,line.axial),term(line.momentum,line.axial_momentum));
}

inline auto attach(const evaluated_line& line,bool right) {
    return attach(line,right,[](long double x){return x;},[](const open_value& x) {
        return ct_value{{},x.uv,x.single_pole,x.finite};
    });
}
} // namespace decay_current_detail
} // namespace hepcat::sm_loop
