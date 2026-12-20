# The incoming neutral vertex in W pair production

For $\ell^-\ell^+\to W^-W^+$, the photon, $Z$ and Higgs couple the
incoming lepton pair to the outgoing W pair. This calculation corrects
the **lepton end** of these three exchanges. It also includes the
bosonic two-point products and the on-shell shifts assigned to these
exchanges. The [charged exchange](SM-ww-current.md) and
[closed fermion loops](SM-ww-closed.md) are separate.

Keep the complex UV pole, IR pole and finite part together. Bosonic
corrections to the **W end**, boxes and real radiation remain necessary
for the complete electroweak correction. No rate is assigned to this part.

## Obtain the symbolic expression

Use model 1, the physical helicities of the incoming negative lepton,
positive lepton, outgoing W- and W+ in that order and twice-helicities
in C++. Zero denotes a longitudinal W. The following calls need no
numerical integral library.

```cpp
#include "model.hpp"
#include "sm_ww_neutral.hpp"
using namespace hepcat::sm_loop;

const hepcat::model sm("models",1,"SM",4);
const ww_spins h{-1,1,0,0};
const auto form=sew_ww_neutral(sm,"e",h);
const auto tex=form.loop.latex();
const auto wl=form.loop.mathematica();
```

The command line interface uses signs instead of twice-helicities.
From the repository root, with the [native build](../../csource/README.md)
in `tests/results/build`, run

```sh
b=tests/results/build
"$b/hepcat-loop-formulas" models sm wwneutral.e.-+00.loop latex > "$b/neutral.tex"
"$b/hepcat-loop-formulas" models sm wwneutral.e.-+00.loop mathematica > "$b/neutral.wl"
```

The variables `LoopS` and `LoopCosTheta` are the center-of-mass energy
squared and the cosine of the angle from the negative lepton to the W-.
The two-component spin products have already been evaluated for this
spin choice. The masses, couplings and regulated integral moments remain
symbolic. See [the integral conventions](SM-pair-integrals.md).

| Member | Contents |
| --- | --- |
| `born` | Complete tree amplitude |
| `exchange` | Sum of the photon, Z and Higgs trees |
| `fermion.full` | Two fermions at the internal neutral end, weak exchange |
| `boson.full` | Two bosons at the internal neutral end |
| `photon.full` | Virtual photon joining the incident lepton and antilepton |
| `bosonic` | Bosonic neutral insertions, input shifts and both W residues |
| `external` | Incident lepton residues and the mass shift in its Yukawa coupling |
| `loop` | The three full vertex terms plus `bosonic` and `external` |

In the command use `fermion`, `boson` or `photon` for a full vertex
and append `_dual` for the corresponding `.projected` diagnostic. Each
full vertex already contains the dual contraction.

## How the two spin sums enter

Let $Q,R$ be the outgoing W momenta and $X,Y$ their spinor products,
with $2X\cdot Y=\operatorname{tr}(X\bar Y)$. The neutral source is
$$
 J=(X\cdot Y)(Q-R)+2(R\cdot X)Y-2(Q\cdot Y)X .
$$
Because $X\cdot Q=Y\cdot R=0$ and $Q^2=R^2$, $(Q+R)\cdot J=0$.
The source entering the two internal fermions is therefore
$$
 \left(\frac{e\,g_{\gamma i}}s+
 \frac{g_{ZWW}g_{Zi}}{s-M_Z^2}\right)J_i,\qquad
 \frac{y_i g_{hWW}}{s-M_h^2}\,X\cdot Y,\qquad
 J_L=J,\quad J_R=\bar J .
$$
The couplings here belong to the internal species. The same source
can be joined to the two internal bosons. The two open-line kernels
also accept a fermion spectator in [pair production](SM-pair-weak.md).
Only the source changes. Transversality at this end does not permit
dropping a massive longitudinal product inside the loop.

Write $B_s=B_V+B_h$ for the sum of the vector and Higgs trees.
The lepton residue shifts multiply the left and right vector terms
separately. The scalar tree gets
$[(\delta Z_L+\delta Z_R)/2+\delta m_\ell/m_\ell]B_h$.
The explicit W mass in the two scalar couplings cancels. Their
remaining parameter variation is $2(\delta e/e-\delta s_W/s_W)B_h$.
The closed fermion part of the bosonic input shifts is accounted for
in `sew_ww_closed`. The neutrino exchange has its own variation in
`sew_ww_current`.

For $u=\alpha/(4\pi)$ the virtual photon has UV coefficient
$u(B_V+4B_h)$ and finite angular term $-u(2B_V+4B_h)$.
With $\cosh\chi=s/(2m_\ell^2)-1$, the **total IR coefficient of this
block** is
$$
 2u\left[(\chi-i\pi)\coth\chi-2\right] B_s .
$$
Each pair of external residues contributes $-2u B_s$. The timelike
product has an imaginary pole even at zero widths.

## Evaluate and check

Build with `HEPCAT_SM_PAIR=ON` and COLLIER. The following calls evaluate
both the numerical kernel and the saved symbolic expression.

```cpp
const auto in=model_ew_inputs(sm);
const ww_neutral neutral(sm,"e",in);
const auto event=neutral.evaluate(250000.L,0.30L);
const auto amplitude=event.helicity(h).loop;
const auto replay=evaluate_ww_expression(form.loop,sm,in,250000.L,0.30L);
const auto interference=event.loop;
```

Use `.uv`, `.ir` and `.finite` for the complex coefficients. The event
returns the sum of $2 B^*V$ over W spins averaged over incident spins.
Here $B$ includes neutrino exchange. The native example and the
[generated SPINAS project](SM-ww-spinas.md) use the same inputs.

```sh
"$b/hepcat-sm-loop" models ww --neutral
"$b/hepcat-sm-loop" models ww --spinas "$b/ww-project"
ctest --test-dir "$b" -R '^sm_ww_' --output-on-failure
```

The [test](../../tests/checks/sm-ww-neutral.cpp) checks 36 spin choices,
three energies and three angles with the model electron and with a
diagnostic 35 GeV lepton, including its changed Yukawa coupling. It
replays the symbolic expression for all 648 cases, tests muon and tau
beams and checks a factor of two change in the scale.

* The signed [vertex](../../tests/checks/ew-ww-neutral-reference/)
  and [shift](../../tests/checks/ew-ww-neutral-shifts/) comparisons
  use independent Feynman calculations. The vertex check shares COLLIER.
* [MadLoop](../../tests/checks/ew-ww-neutral-madloop/) checks real and
  imaginary interference projections for the three groups before
  longitudinal completion, local angular terms and subtractions.
  The tables retain the original photon results and a replay preserving
  the external mass shells at the integral interface.
* The generated client constructs its own SPINAS tree, links to HEPCAT
  for the virtual amplitudes and repeats the physical-electron tests.
