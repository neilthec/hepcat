# The open charged current in lepton annihilation to a W pair

Consider an incoming charged lepton and its antiparticle and two stable
outgoing W bosons. One tree product contains the neutral lepton between
the two charged ends. We correct each end and the intervening spin sum.
We also include the parameter and external residue shifts belonging to
this tree, with closed fermion loops already counted
[separately](SM-ww-closed.md).

**This is one part of the virtual amplitude.** Its ultraviolet and
infrared coefficients are useful tests. The finite coefficient by itself
does not give a change in the cross section. Further virtual terms
and real photon emission are required.

## A signed amplitude

Use model 1, zero widths, real on-shell subtractions, the Thomson
charge and diagonal mixing. The charged lepton is massive and its
neutral partner is massless. Specify the physical helicities of the
incoming negative lepton, incoming positive lepton, outgoing W- and
outgoing W+ in that order. Use twice the helicities in C++.

```cpp
#include "model.hpp"
#include "sm_ww_current.hpp"
using namespace hepcat::sm_loop;
const hepcat::model sm("models",1,"SM",4);
const ww_spins h{-1,1,0,0};
const auto form=sew_ww_current(sm,"e",h);
const auto tex=form.loop.latex();
const auto wl=form.loop.mathematica();
```

The signed expression depends on the model parameters, squared
collision energy `LoopS`, scattering cosine `LoopCosTheta`, dimension
and integral moments. It requires no fitted coefficients, kinematic
samples or numerical library. To write a single expression from the
checkout root, use the [native build](../../csource/README.md).

```sh
b=tests/results/build
"$b/hepcat-loop-formulas" models sm wwcurrent.e.-+00.loop latex > "$b/current.tex"
"$b/hepcat-loop-formulas" models sm wwcurrent.e.-+00.loop mathematica > "$b/current.wl"
```

Replace `e` by `m` or `l` for a muon or tau beam. The last word selects
a coefficient. The five triangle products each include the two ends.

| Selector | Expression |
| --- | --- |
| `born` | Full signed Born amplitude |
| `exchange` | Its neutrino term $B_t$ |
| `fermion` | Two fermion spin sums and a Z |
| `charged` | Charged lepton with W and Z |
| `neutral` | Neutral lepton with W and Z |
| `scalar` | Charged lepton with W and Higgs |
| `photon` | Charged lepton with W and photon |
| `partner` | Neutrino two-point insertion |
| `shifts` | On-shell variations multiplying $B_t$ |
| `loop` | Five triangle products, partner and shifts, without the tree |

For the five triangle products and the partner term, `.full` gives
the continued result in C++. The diagnostic `.projected` keeps only
the dual spinor sum before the angular continuation. Append `_dual`
to the corresponding selector for this diagnostic.

## How the open end is reduced

Write $p$ for the electron momentum, $X$ for the spin product of the
outgoing W and $q=p-p_3$ for the momentum of the neutral lepton.
The opposite end uses the reversed order. Let $w=M_W^2$ and $t=q^2$.
We use $q$ as a two-component momentum matrix and retain $t$.
For a two-point insertion the identity
$\bar q q\bar q=t\bar q$ cancels one of the two denominators.
The remaining product is $B_t\Sigma_L(t)$. The internal field
variation cancels between the two vertices and the insertion.

For the two vector links let $L=q-k$, $R=p-k$, with squared masses
$A,B$. Call the cyclic three-vector spinor product $H$ and keep $X$
fixed. Inserting the link momenta in place of the spin products gives

$$
 H(L,V)=(w-R^2)(X\cdot V)+(R\cdot X)(R\cdot V),\qquad
 H(L,R)=w(R\cdot X).
$$

Here $U\cdot V=\operatorname{tr}(U\bar V)/2$ and
$(q-p)\cdot X=0$. The term $R^2-B$ cancels a denominator.
For the inner fermion use $k\bar k=[m^2+(k^2-m^2)]1$. After a
cancellation, shift the integration variable to the first surviving
link. The product $(R\cdot X)k$ can still require a second moment
of a two-link integral. The code keeps that moment. The finite angular
terms arise from the order-$\epsilon$ part of the contractions
multiplying a pole in $D=4-2\epsilon$.

Each charged end supplies $\delta g/g$ and half the charged
external residues. The on-shell shifts are
$B_t[2(\delta e/e-\delta s_W/s_W)+\delta Z_W+\delta Z_{\ell,L}]$.
The parameter and W variations use the bosonic sector. The lepton
residue includes both weak and photon terms. In particular we take
the regulated W derivative before expanding near the photon endpoint.

## Numerical checks

Build with [COLLIER](SM-pair-integrals.md) and `HEPCAT_SM_PAIR=ON`.
Use a positive energy above threshold and a cosine strictly between
$-1$ and $1$. The formula evaluator takes energy **squared** in GeV$^2$.

```cpp
const auto in=model_ew_inputs(sm);
const auto value=evaluate_ww_expression(form.loop,sm,in,250000.L,0.3L);
const ww_current process(sm,"e",in);
const auto result=process.evaluate(250000.L,0.3L);
const auto amplitude=result.helicity(h).loop;
```

Compare `value` and `amplitude` term by term. For the spin choice
above, with the common overall $i$ removed, we get

| Coefficient | Signed amplitude |
| --- | ---: |
| UV pole | $0.05631565653$ |
| IR pole | $-0.1430144910$ |
| Finite | $-1.569409887+0.001461551293i$ |

The corresponding `result.loop` contains twice the product with
the conjugate of the **full** tree, summed over W spins and averaged
over incident spins. Run `hepcat-sm-loop models ww --current` for nine
points, or generate the [SPINAS client](SM-ww-spinas.md).
The original `ww` and `ww --spinas DIR` commands remain available.

The sum has a local UV coefficient $3g^2tB_t/(128\pi^2 w)$.
For $\cosh\chi=(m^2+w-t)/(2mM_W)$, the IR coefficient is
$(\alpha/\pi)(\chi\coth\chi-1) B_t$. Keep both coefficients
when combining contributions. The regression doubles the scale and
checks that the finite change is the sum of the residues times $\log 4$.

Build `test_sm_ww_current`, `test_sm_ww_closed`, `hepcat-sm-loop` and
`hepcat-loop-formulas`, then run
`ctest --test-dir "$b" -R '^sm_ww_' --output-on-failure`.
Set `SPINAS_ROOT` at configuration time to include the generated project.

* The [signed reference](../../tests/checks/ew-ww-current-reference/README.md)
  uses an independent Feynman calculation with Cartesian moments through
  degree six. It shares COLLIER. The maximum absolute discrepancy for
  the assembled charged current was below $4.3\times10^{-14}$ in
  648 spin cases. Half use model 1 and half use a diagnostic 35 GeV
  incident mass with the matching Yukawa coupling.
* The [MadLoop check](../../tests/checks/ew-ww-current-madloop/README.md)
  covers 3,888 polarized interferences and 108 spin averages of the
  six dual projections. It tests the physical internal species before
  restoring the massive longitudinal products, finite angular shifts
  and on-shell subtractions. The precision replay uses the known
  external squared masses at the scalar integral boundary for the
  photon triangle. We keep the native results separately. In the
  replay, the largest fixed-spin difference divided by the spin-averaged
  Born square was below $7.4\times10^{-13}$ with binary128 integrals.
