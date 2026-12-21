# Two incoming electroweak bosons and an open fermion pair

Use model 1 with diagonal charged currents. The photon is included in
the electroweak correction. The QCD correction is returned separately
and vanishes on a lepton line.

| First two particles | Particle at position 3 | Particle at position 4 | Families |
| --- | --- | --- | ---: |
| AA, AZ, Ah, ZZ, Zh, hh | e, m, l, u, d, s, c, b, t | antiparticle of 3 | 54 |
| W+A, W+Z, W+h | ne, nm, nl, u, c, t | E, M, L, D, S, B respectively | 18 |
| W-A, W-Z, W-h | Ne, Nm, Nl, U, C, T | e, m, l, d, s, b respectively | 18 |
| W+W- | ne, nm, nl and the nine massive fermions | antiparticle of 3 | 12 |

The [neutral reaction with outgoing neutrinos](SM-neutrino-boson.md)
has its own entry point. Particle labels here specify physical incident
and outgoing particles. Put incident particle 1 on the positive z axis
and particle 3 in the positive x half of the x-z plane. The scattering
angle is measured from particle 1 to particle 3, also for a negative W.

## Using the result

```cpp
using namespace hepcat::sm_loop;
const hepcat::model sm("models",1,"SM",4);
const auto in=model_ew_inputs(sm);
const auto f=sew_boson_pair(sm,"W+A","ne",'L','x',-1,1);
const auto formula=f.ew.mathematica_compact();
boson_pair kernel(sm,"W+A","ne",in);
const auto point=kernel.evaluate(500.L*500.L,-.4L);
const auto v=point.helicity(0,2,-1,1);
```

Include `model.hpp` and `sm_boson_pair.hpp`. Keep the model alive as long
as the kernel. The symbolic result has `tree`, `ew` and `qcd` members,
each an `amp_expression` ordered as in the table. Use `x`, `y` for
transverse polarizations, `L` for a longitudinal polarization and
`h` for a scalar. Fermion signs denote twice the physical helicity.
For the numerical calculation enable `HEPCAT_SM_PAIR` with the tensor
integral library. The optional third argument to `evaluate` is the
unsquared subtraction scale in GeV. The first two arguments are the
invariant s and the cosine of the scattering angle. Both incoming and
outgoing pairs must be above threshold and the cosine strictly between
−1 and 1.

`point.linear` holds the complex coefficients in the linear basis.
`helicity` rotates both incident polarizations with spin labels −2, 2
and, for a massive vector, 0. Scalars use 0. Each of `v.ew` and `v.qcd`
contains the same `tree` and the corresponding `uv`, `ir` and `finite`.
For a quark pair the coefficient multiplies the color identity.
Massless neutrino states of the other handedness vanish.

```sh
build/hepcat-loop-formulas models sm bosonpair.W+A.ne.Lx.-+.ew mathematica
build/hepcat-sm-loop models boson-pair W+A ne --spinas tests/results/W-ne
cmake -S tests/results/W-ne -B tests/results/W-ne/build -DHEPCAT_BUILD="$PWD/build" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build tests/results/W-ne/build
tests/results/W-ne/build/pair-run models 500 -0.4
```

The exported SPINAS class `boson_pair_project::process` accepts either
`set_kinematics(s,z)` or `set_momenta(p1,p2,p3,p4)` with positive
energies. It reconstructs s and z and reports spin amplitudes in the
stated center-of-mass frame. There is no lab-frame helicity rotation.
`amp2()` sums final spins and colors and averages incident spins.
`interference()` and `interference(true)` return the corresponding
complex \(2 B^* V\) for EW and QCD. The result is virtual. A physical
inclusive NLO cross section additionally needs real radiation and its
infrared subtraction.

## Spinor contraction and integration

The elementary model chooses the species around each open cycle. An
internal fermion spin sum contracts two spinors to a mass or a momentum
dyad. A repeated insertion is reduced with
\(X\bar Y+Y\bar X=2 X\cdot Y\). Each of the two fermion exchange orders
gets both corrected ends, the full intermediate two-point insertion
at its exchanged invariant and the corresponding mass shift. The
annihilation channel keeps the transverse and longitudinal terms of a
massive intermediate particle. The calculation also includes every
permitted closed three-point correction, the open four-corner cycles,
external residues and A-Z mixing. Real on-shell mass, charge and field
shifts leave absorptive terms in the virtual amplitude.

The generated project exports a common symbolic expression per sector
in Mathematica and LaTeX. `linear.tsv` supplies one row of `LoopInput`
coefficients per polarization and spin. Multiply by the listed phase
\(i^{n_y}\) after substitution. An isolated fixed-spin formula from
`sew_boson_pair` already includes this phase. `LoopS` and `LoopCosTheta`
remain symbolic. Terms such as `LoopPairMoment` retain the chord
invariants, masses and contracted products. The integration library
uses the same expression for all spin choices, with one integral table
per kinematic point and scale. No numerical bindings survive in the
prepared expression.

The tensor evaluator `evaluate_laurent` retains UV, double IR and
single IR poles and the finite part. It keeps \(D=4-2\epsilon\) through
second order when multiplying a double pole. For example
\((D-4)^2 C_0(0,0,s;0,0,0)\) contributes \(4/s\) at finite order.
The conversion of the integral normalization by
\(\pi^2 V_{\rm IR,2}/6\) is already included in the integral library.
The older single-pole call rejects a result with a nonzero double pole.

## Checks

```sh
ctest --test-dir build --output-on-failure -R '^(sm_boson_pair.*|sm_tensor_laurent)$'
```

The generated comparisons use \(\sqrt{s}=300,500,800\) GeV and
\(\cos\theta=0.3,-0.4,0.27\), respectively. Replace 300 by 400 for
a top pair. The checks use \(\mu=M_Z\), with selected scale replays
at \(2 M_Z\). They test cancellation of UV poles and the expected soft
poles. The separate Feynman checks give signed amplitudes in both spin
bases. MadLoop checks use the complex interference and tree square at
fixed helicity and after spin averaging. See the independent
[neutral](../../tests/checks/neutral-charged-reference/README.md) and
[charged](../../tests/checks/charged-current-boson-reference/README.md)
references for phase conventions. The comparison with an external top
uses the same left-handed residue convention on both sides. For an
unstable external W or top, imposing real mass shifts alone can leave
an absorptive remainder in the photon Ward check. The independent
complex-shift diagnostics are separate from the real-pole benchmark.
