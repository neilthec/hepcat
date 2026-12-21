#pragma once
#include "amp_expression.hpp"
#include "sm_fermion_loop.hpp"

#include <complex>
#include <functional>
#include <map>
#include <string>
#include <vector>

namespace hepcat {
namespace validation { struct point; }
namespace sm_loop {

// One Born coefficient and its first variation. All four components may
// be complex after contraction with external two-component spinors.
struct ct_value {
    using number = std::complex<long double>;
    number tree{}, uv{}, ir{}, finite{};
    ct_value() = default;
    ct_value(long double x) : tree(x) {}
    ct_value(number x) : tree(x) {}
    ct_value(number x, number u, number i, number f) : tree(x), uv(u), ir(i), finite(f) {}
    static ct_value variation(ew_term d) { return {{},d.uv,d.ir,d.finite}; }
    friend ct_value operator+(ct_value,ct_value);
    friend ct_value operator-(ct_value,ct_value);
    friend ct_value operator-(ct_value);
    friend ct_value operator*(ct_value,ct_value);
    friend ct_value operator/(ct_value,ct_value);
};
ct_value ct_power(ct_value,int exponent);
ct_value ct_sqrt(ct_value);

struct qcd_constants {
    ew_term coupling; // relative change in g_s, not in alpha_s
    ew_term gluon;    // full field change in the chosen external gluon convention
    // SU(3) MS-bar coupling with n active triplets. Include finite
    // threshold matching separately when changing flavor schemes.
    static qcd_constants msbar(long double alpha_s,unsigned n,ew_term gluon);
};

// Label the two-component end actually used by this tree summand.
// The conjugate particle maps angle and square to the opposite chiralities.
enum class ct_end { none, angle, square };
struct ct_leg {
    std::string field;
    ct_end end = ct_end::none;
};

// First-order change of explicit parameters, before any numerical input.
// Each independent variable X acquires an additive model-scoped DeltaX.
// Keep the supplied spinors and external momenta fixed.
amp_expression symbolic_parameter_variation(const model&,const std::vector<std::string>& legs,
                                             const amp_expression& tree);

class sm_counterterms {
  public:
    using fields = std::vector<ct_leg>;
    using tree_block = std::function<ct_value(const fields&)>;
    using matter = std::map<std::string,fermion_constants>;

    // Supply additive pole-mass shifts and full field constants. A missing
    // fermion entry is an error. Use zero entries to select an isolated sector.
    sm_counterterms(const model&,ew_inputs,ew_constants,long double alpha_s,qcd_constants,
                    const matter&);
    static sm_counterterms on_shell(const model&,ew_inputs,long double alpha_s,qcd_constants);

    // Select only closed fermion loops in the electroweak products. Open
    // fermion shifts then vanish. Strong shifts are optional and explicit.
    static sm_counterterms closed_fermions(const model& m) {
        return closed_fermions(m,model_ew_inputs(m),model_alpha_s(m));
    }
    static sm_counterterms closed_fermions(const model& m,ew_inputs in) {
        return closed_fermions(m,in,model_alpha_s(m));
    }
    static sm_counterterms closed_fermions(const model&,ew_inputs,long double alpha_s,
                                           qcd_constants={});

    ct_value parameter(const std::string& name) const;
    ct_value mass(const std::string& field) const;
    ct_value pole(ct_value::number s,const std::string& field) const;
    // Includes the tadpole contribution from shifting the minimum.
    ct_value scalar_potential(unsigned legs) const;

    // The callback evaluates the amputated tree in the same external
    // spinor basis on every call. A neutral replacement changes the
    // interaction only. 'A' means an open photon with the supplied dyad.
    ct_value insert(const fields&,const tree_block&) const;

    // Explicit model-parameter dependence only. No leg factors, change
    // of external spinors or tadpole correction implicit in a reduced tree.
    ct_value differentiate(const amp_expression&,const validation::point&,
                           const std::vector<int>& color_representations={}) const;

    // Substitute UV, IR and finite shifts into a previously generated
    // symbolic_parameter_variation. The Born component is zero.
    ct_value evaluate_variation(const amp_expression&,const validation::point&,
                               const std::vector<int>& color_representations={}) const;

  private:
    std::map<std::string,ct_value> slots_;
    std::map<std::string,ct_value> params_,masses_,angles_,squares_;
    ct_value za_,az_,tadpole_;
};
} // namespace sm_loop
} // namespace hepcat
