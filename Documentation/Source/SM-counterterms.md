# Inserting one-loop counterterms into a sewn tree

Start with a tree before imposing conditions on internal lines. A term
that vanishes on one of their poles can change the first variation.
Keep the external momenta and the spinors representing the external
states fixed. All particle names below are incoming.

## Obtain a symbolic expression

The following example takes only the constructive SM model. It produces
the tree and the first variation of its explicit parameters before
choosing masses, momenta, a scale or a subtraction scheme.

~~~cpp
#include "sm_counterterms.hpp"
#include "sewing_model.hpp"
#include <iostream>

int main() {
    hepcat::model sm("models", 1, "SM", 4);
    auto inputs = hepcat::make_sewing_model(sm);
    const std::vector<std::string> legs{"ne","Ne","nm","Nm"};
    std::size_t count = 0;
    auto tree = hepcat::generation::sew_matched_trees(inputs.blocks, legs, count);
    auto change = hepcat::sm_loop::symbolic_parameter_variation(sm, legs, tree);
    std::cout << tree.latex() << '\n' << change.latex() << '\n';
}
~~~

Link the executable to `hepcat_sm_loop`. Both expressions are native
`amp_expression` objects. The change uses an additive, model-scoped
`DeltaX` for each independent variable `X`. A dependent quantity such
as `MZ` is differentiated through its definition in the model file.
The graph traversal applies the sum, product and power rules. No division
by the tree amplitude is required, even if the tree vanishes.

For the neutrino example the momentum products vanish by the external
spinor identities. With $c_W^2=1-s_W^2$ and $M_Z=M_W/c_W$ this leaves

$$
 {\cal M}=-\frac{e^2\langle13\rangle[24]}
                   {2s_W^2c_W^2(s_{12}-M_Z^2)},
 \qquad
 \delta_{\rm par}{\cal M}={\cal M}
 \left[
  2\left(\frac{\delta e}{e}-\frac{\delta s_W}{s_W}
                    -\frac{\delta c_W}{c_W}\right)
  +\frac{\delta M_Z^2}{s_{12}-M_Z^2}\right].
$$

Here $\delta M_Z^2$ means $\delta(M_Z^2)=2M_Z\delta M_Z$. The second
term gives a double pole before adding the loop products. There are
four external ends. Their contribution is
$(\delta Z_{\nu_e,L}+\delta Z_{\nu_\mu,L}){\cal M}$.

## Substitute a renormalization prescription

Use [electroweak](SM-ew.md) and [fermion](SM-fermion-loops.md) pole
subtractions with the same masses and scale. The example above has no
external gluons, so the gluon field input has no effect.

~~~cpp
// Add #include "validation_numeric.hpp" to the preceding source.
// Continue inside main after obtaining change.
using namespace hepcat::sm_loop;
ew_inputs in;
const auto strong = qcd_constants::msbar(.118L, 6, {});
const auto ct = sm_counterterms::on_shell(sm, in, .118L, strong);
const auto point = hepcat::validation::sample_point({0,0,0,0}, 1823);
const auto d = ct.evaluate_variation(change, point);
std::cout << d.uv << ' ' << d.ir << ' ' << d.finite << '\n';
~~~

The direct numerical alternative `ct.differentiate(tree, point)` carries
the Born coefficient along with its variation. The previously generated
variation has no Born part. For a colored process, supply the signed color
representations in the external order as the third argument of either
method. Color and external spinor products use the same native numerical
evaluator as the tree calculations.

Both methods vary **only the explicit parameters of the expression**.
In particular, an external spinor is never differentiated through its
mass shell. A reduced expression can hide the chiral end of a fermion,
the vertex where a Higgs mass entered or a neutral interaction that
vanishes for the physical external state. To keep this information,
insert the shifts on the open products before making those reductions.

## Vary open products

`ct_value` carries a tree coefficient and the coefficients of the UV
pole, IR pole and finite change. All four entries can be complex.
Multiplication keeps $A\,\delta B+\delta A\,B$. The product
$\delta A\,\delta B$ would count a two-loop contribution and is dropped.

Use `ct.parameter("EE")` and `ct.mass("W+")` for the corresponding
first-order quantities. `ct.pole(s, "h")` varies $1/(s-M_h^2)$.
`ct.scalar_potential(3)` and `ct.scalar_potential(4)` also include
the displacement of the minimum. In the potential the change of
$M_h^2$ is $\delta M_h^2+\delta t/v$, whereas the change in the pole
position is just $\delta M_h^2$.

For four Higgs bosons let `channels` contain $s_{12},s_{13},s_{14}$.

~~~cpp
auto result = ct.insert({{"h"},{"h"},{"h"},{"h"}}, [&](const auto&) {
    auto value = ct.scalar_potential(4);
    for (auto s : channels)
        value = value - ct_power(ct.scalar_potential(3), 2) * ct.pole(s, "h");
    return value;
});
~~~

`insert` adds one half of the appropriate field change per external
end. For a fermion use `ct_end::angle` or `ct_end::square` according
to the spinor used in the open product. Angle on a particle and square
on its antiparticle select the left field. The opposite pair selects
the right field. Split different chiral products before calling
`insert`. Internal field changes cancel between adjacent products
and the joining two-point correction. Use the resulting connected tree
variation with unsubtracted loop products, without adding a second copy
of the same shifts on internal lines.

A photon end also receives $\delta Z_{Z\gamma}/2$ times the product
with a $Z$ interaction. A $Z$ end receives $\delta Z_{\gamma Z}/2$
times the product with a photon interaction. The callback receives
the changed field name, `Z` or `A`, for one leg at a time.
Use the **original momentum and polarization dyad** on every call.
Substituting a tree evaluated at a different external mass shell would
give a different answer. The code uses the Born part of each replacement
even if the original Born product vanishes.

The strong shifts can be supplied directly as `qcd_constants`.
The two inputs are the relative change of $g_s$ and the gluon field
change in the external normalization being used. The optional SU(3)
`msbar` helper takes $\alpha_s$, the active triplet count $n_f$
and the gluon field change. It sets the UV coefficient of
$\delta g_s/g_s$ to $-(11-2n_f/3)\alpha_s/(8\pi)$.
It does not choose a gluon field convention or perform finite
heavy-flavor threshold matching.

For only the closed electroweak fermion contribution use
`sm_counterterms::closed_fermions(sm, in)`. This selects the closed
fermion portion of the pole subtractions, sets open fermion shifts to
zero and by default omits the strong shifts.

## Checks

~~~sh
b=tests/results/ct
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" --target test_sm_counterterms -j2
ctest --test-dir "$b" -R '^sm_counterterms$' --output-on-failure
~~~

The [test](../../tests/checks/sm-counterterms.cpp) compares the symbolic
and direct paths at two parameter sets and checks the neutrino formula
above. It checks neutral mixing in both directions, a zero Born term, a
charged current, an explicit gluon field change, a colored two-gluon
tree and the coupling powers of trees through six points.

For a further check, select the proper closed fermion cycles for three
and four external Higgs bosons. In the box the two alternating dyad
pairs give two determinants. In the triangle any of the three links can
supply the mass and the other two give one determinant. Each starting
spinor type gives a trace of two. Including all orders and the closed
fermion sign, the coefficient of the logarithmic UV pole is

$$
  -\frac{24}{16\pi^2 v^n}\sum_f N_{c,f}m_f^4,\qquad n=3,4.
$$

The potential and external Higgs insertions cancel this pole for both
multiplicities. This check probes the pole and vacuum prescriptions.
It does not establish finiteness of other sectors or supply the
remaining virtual corrections or real radiation.
