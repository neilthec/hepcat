# The electroweak virtual amplitude for a W pair

For $\ell^-\ell^+\to W^-W^+$ this is the sum of the virtual contributions at one loop. W bosons are stable. Model 1 supplies the physical charged fermion masses, couplings and diagonal flavor mixing. We use the Thomson charge, real on-shell mass subtractions, zero widths and $\mu=M_Z$ by default. There is a soft pole. The virtual interference alone is not a physical rate.

### Run from the repository root

Build with [COLLIER](SM-pair-integrals.md) and `HEPCAT_SM_PAIR=ON`. The reference run uses the binary128 integral library. The CLI accepts energies in GeV, while the C++ point evaluator uses $s$ in GeV².

~~~sh
b=tests/results/build
cmake --build "$b" --target hepcat-sm-loop hepcat-loop-formulas test_sm_ww_virtual
"$b/hepcat-sm-loop" models ww --full
"$b/hepcat-loop-formulas" models sm wwvirtual.e.-+00.loop latex > "$b/w-pair.tex"
"$b/hepcat-loop-formulas" models sm wwvirtual.e.-+00.loop mathematica > "$b/w-pair.wl"
ctest --test-dir "$b" -R '^sm_ww_virtual' --output-on-failure
~~~

~~~cpp
#include "model.hpp"
#include "sm_ww_virtual.hpp"
#include "sm_ww_spinas.hpp"

using namespace hepcat::sm_loop;
hepcat::model sm("models",1,"SM",4);
const auto in=model_ew_inputs(sm);
const ww_spins h{-1,1,0,0};
const auto formula=sew_ww_virtual(sm,"e",h);
const auto wl=formula.loop.mathematica_compact();
const auto tex=formula.loop.latex_compact();
const auto v=evaluate_ww_expression(formula.loop,sm,in,250000,0.3L);

const ww_virtual process(sm,"e",in);
const auto point=process.evaluate(250000,0.3L);
const auto spin=point.helicity(h);
write_ww_spinas(sm,"e","tests/results/ww-spinas",in);
~~~

Choose "m" or "l" for muon or tau beams. The ordered spin labels are twice the physical helicities, in the order of the negative lepton, positive lepton, W- and W+. The scattering cosine refers to the outgoing W- relative to the negative lepton. Evaluate the full result in the [generated client](SM-ww-spinas.md) with

~~~sh
ww-run --full models 500 0.3
~~~

The two calls above return the same complex Laurent coefficients in `v` and `spin.loop`. The program prints the following results.

| Quantity | Real part | Imaginary part |
| --- | ---: | ---: |
| Born, $(-,+,0,0)$ | -0.132359119835 | 0 |
| IR pole, same spin | -0.004619618151 | 0.001034835208 |
| Finite, same spin | -0.057246147247 | -0.006567595212 |
| IR pole, averaged $2B^*V$ | 0.004619864288 | -0.001034890345 |
| Finite, averaged $2B^*V$ | 0.049656730053 | 0.011060918519 |

The numerical result stores the UV coefficient as well. It must cancel without setting it to zero. For the spin average, multiply the signed virtual amplitude by twice the complex conjugate of the Born amplitude for the same spins, sum and divide by four. Take the real part only at the end.

### Which products are added?

We add the [closed fermions](SM-ww-closed.md), [open charged current](SM-ww-current.md), [incident neutral vertices and shifts](SM-ww-neutral.md), [outgoing vertices](SM-ww-outgoing.md) and the boxes. The latter include the local four-point ends. The CLI names for the expression after the last dot are

| Member | Meaning |
| --- | --- |
| born | Complete Born amplitude |
| one, two, three | 21, 6 and 4 boxes with this number of internal fermion links |
| contact | Six triangles where the external W bosons meet at one four-point interaction |
| boxes | Sum of the preceding four groups |
| loop | Complete renormalized one-loop coefficient |

In C++ each of the four groups contains a full amplitude and a dual projection. The suffix `_dual` selects the projection in the CLI. It is used for a separate diagnostic and is never added to the full amplitude.

### From the spinor line to the integral

Orient each cycle from the charged particle through the fermion links. A mass term interchanges the two spinor spaces. A momentum insertion places $k+q_i$ or its adjugate between adjacent ends. The identity

$$
 U\bar V+V\bar U=2(U\cdot V)\mathbf 1
$$

moves repeated insertions together. For instance $k\bar X k=2(k\cdot X)k-k^2 X$. The remaining spinor product contains at most one $k$. If one remains, treat the whole sandwich as a linear function of $k$. For a metric contraction this function acts on the other slot. For a shift it acts on the shift itself. This avoids expanding the numerator in coordinates or introducing external spinors for the loop momentum.

The expression uses `LoopPairMoment[N,c,a,l,...]` for a contracted tensor integral with numerator $(k^2)^a\prod_{i=1}^l(k\cdot U_i)$. The shifts are $q_0=0,q_1,\ldots,q_{N-1}$. The invariant arguments are the cyclic squared differences followed for a box by the two diagonals $(02,13)$. Next come the $N$ squared masses starting with the unshifted line. For each $i$ append its products with $q_1,\ldots,q_{N-1}$ and then with $U_1,\ldots,U_{i-1}$ in order. These are explicit algebraic coefficients. For $c=1$ a closed trace gives $4-2\epsilon$ and its finite pole contribution. For the diagnostic $c=0$ the trace gives four. The integral uses the [same normalization](SM-pair-integrals.md) as the scalar coefficients. The tensor rank is $2a+l$, at most seven.

For a trace in a box, write $k^2=(k^2-m_0^2)+m_0^2$. Each cancellation removes the first denominator and leaves a triangle. Recenter at $\ell=k+q_1$ and expand the remaining insertions in $\ell$ and $-q_1$. This is exact for the continued loop momentum. The diagnostic dual product has a four-dimensional numerator, so it uses the unreduced tensor integral. The two prescriptions for the continued trace were tested separately on the 648 signed amplitudes. In double precision this division reduced the largest absolute difference from the independent signed result from $1.41\times10^{-10}$ to $3.06\times10^{-12}$. The test tolerance is unchanged.

The compact outputs name repeated expressions in evaluation order. The Wolfram version uses a local table inside Module and retains the external mass rules. The TeX and plain versions list the definitions followed by the result. The C++ expression itself is independent of the output format.

### What was verified?

* [Signed Feynman amplitudes](../../tests/checks/ew-ww-box-reference/) test real and imaginary parts of the sum for 648 cases. They use a separate contraction and share the integral library. The largest absolute difference was below $2.6\times10^{-12}$.
* [Independent MadLoop reductions of the four groups](../../tests/checks/ew-ww-box-madloop/) test the dual projections for 2,592 spin choices and 72 averages.
* [Full virtual comparison](../../tests/checks/ew-ww-full-madloop/) tests the complex interference with no topology or species filter. MadLoop supplies the bare loops and its rational terms. The massive on-shell shifts are calculated separately because the default UFO uses massless light fermions for its counterterms. Both the unmodified invariant values and the replay preserving the external mass shells are retained. With the latter, the largest complex differences were below $2.1\times10^{-11}$ for 648 fixed-spin results and $2.0\times10^{-12}$ for 18 averages, in units of the spin-averaged Born square.
* [The regression](../../tests/checks/sm-ww-virtual.cpp) checks ultraviolet cancellation, the full complex eikonal pole, the response to a scale change and symbolic replay. Half the 648 cases use the model electron mass. The other half use a diagnostic mass of 35 GeV with its corresponding Yukawa coupling.

The [real photon tree](../../tests/checks/ew-ww-real/) is available separately. Real subtraction and integration are still needed to quote an inclusive cross section.
