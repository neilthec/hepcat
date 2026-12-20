# Photon radiation from two charged fermion pairs

For \(e^- e^+\to t\bar t\) and \(e^- e^+\to t\bar t\gamma\), read the
electron and top masses from SM model 1. Keep both masses in the external
spinors, in the longitudinal \(Z\) term and in the Higgs couplings. The
same functions accept a charged lepton beam and any distinct charged
fermion pair with neutral exchange.

Run `hepcat-sm-loop models pairs` for the Born cross section and the
integrated real correction with model masses and zero widths. With
`HEPCAT_SM_PAIR` enabled it also gives the [virtual photon and inclusive
rate](SM-pair-virtual.md).
Use [the SPINAS example](SM-pair-spinas.md) for momentum-level output.

## Inspect a formula

Build the [formula driver](One-loop-formulas.md) and run it from the
repository root. The photon expressions can be large when expanded.

```sh
b=tests/results/formulas
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release
cmake --build "$b" --target hepcat-loop-formulas -j2
f="$b/hepcat-loop-formulas"
"$f" models sm radiation.e.t.born latex > "$b/born.tex"
"$f" models sm radiation.e.t.total mathematica > "$b/real.wl"
"$f" models sm radiation.e.t.interference latex > "$b/interference.tex"
```

Use `.initial` and `.final` for emission from one pair at a time.
The total also contains `.interference`, twice the real part of the
product of one emission amplitude with the conjugate of the other.
All four outputs include the final color and spin sums and the incident
spin average. Only the total gives the full real matrix element squared.

## Evaluate the same spinor contractions

```cpp
#include "model.hpp"
#include "sm_two_mass_photon.hpp"
#include "sm_pair_radiation.hpp"

void example() {
    using namespace hepcat::sm_loop;
    hepcat::model sm("models",1,"SM",4);
    const auto input = model_ew_inputs(sm);
    const auto formula = sew_two_mass_photon(sm,"e","t");
    const auto born_tex = formula.born.latex();
    const auto real_wl = formula.real.total.mathematica();

    const auto k = make_two_mass_photon(sm,"e","t",500.L*500.L,input);
    const auto born = k.born(.3L);
    const auto real = k(45000.L,20000.L,.52L,.93L);
    const auto soft = pair_soft_pole(k,.3L);
    const auto integrated = integrate_pair_radiation(k,input.scale);
}
```

Reuse `k` at fixed energy. The symbolic calculation is independent
of any numerical substitution, so omit `formula` if only numerical
values are needed. The inputs are

| Symbol | Meaning |
| --- | --- |
| `LoopS` | Squared center-of-mass energy \(s\) |
| `LoopCosTheta` for the Born term | Cosine of the angle between the electron and top |
| `LoopX`, `LoopY` | \(x=2(p_t,k_\gamma)\), \(y=2(p_{\bar t},k_\gamma)\) |
| `LoopCosTheta` for radiation | \(z\), cosine of the angle between the electron and photon |
| `LoopPhi` | Electron azimuth in radians about the photon, measured from the top plane |

Take all momenta here future directed. The product \((p,q)\) is
\(\tfrac12\operatorname{tr}(p\,\bar q)\) with the two-component
adjugate \(\bar q\). For \(d=x+y\), the photon energy is
\(d/(2\sqrt s)\) and the pair has squared mass \(s-d\). Require
\(x,y>0\) and \(xy(s-d)/d^2\ge m_t^2\). The Born square is
dimensionless, and the real square has units of \({\rm GeV}^{-2}\).

## What gets sewn

In the photon frame set
\(k_\gamma=\operatorname{diag}(d/\sqrt s,0)\).
Let \(X\) be either transverse photon dyad and use \(X_i=X,\bar X\)
for the two chiralities. For emission from the final pair, multiply
the left and right spinor ends, respectively, by

\[
  \frac{2(p_t,X)\mathbf 1+X_i(k_\gamma)_{1-i}}{x},
  \qquad
  \frac{-2(p_{\bar t},X)\mathbf 1-(k_\gamma)_{1-i}X_i}{y}.
\]

Add the two insertions. For the incoming pair the corresponding
outgoing momenta are \(-p_{e^+},-p_{e^-}\) in that order. This changes
the denominators to \(-2(p_{e^+},k_\gamma),-2(p_{e^-},k_\gamma)\).
Putting \(X=k_\gamma\) gives opposite unit insertions within each
pair, so either pair separately satisfies the photon Ward identity.

For initial emission the neutral exchange carries squared momentum
\(s-d\). For final emission it carries \(s\). The chiral beam spinor
products give a dyad \(J\) for the \(Z\) exchange. Use the full
\(J-P(P,J)/M_Z^2\) at transfer \(P\). The scalar exchange joins
opposite chiralities. Add all three neutral exchanges and sum the two
radiation amplitudes before squaring each spin state.

## Soft and collinear regions

`k.scaled(x,y,z,phi)` evaluates \(d^2|\mathcal M_\gamma|^2\)
directly. `k.scaled_at_angle(x,y,z,sine,phi)` also accepts the
nonnegative sine, which avoids reconstructing it from a rounded cosine.
For example, with \(z=\tanh u\) supply \(1/\cosh u\). If the incoming
fermion speed is \(v\), the product of the dimensionless beam denominators is
\(1-v^2 z^2=4m_e^2/s+v^2\sin^2\theta\). This expression retains
the physical peak even for a very light incident fermion.

The formula driver also accepts `radiation.e.t.pole`. This returns
the symbolic real single pole at the two-body scattering angle.
In C++ it is the `soft_pole` member of `sew_two_mass_photon`.

`pair_soft_pole` returns the coefficient of the single soft pole at
a fixed Born angle before multiplying by the flux and two-body phase
space. `integrate_pair_radiation` includes both of these factors.
It returns the Born cross section, the finite remainders from subtracting
the soft limit, and the real pole and finite coefficients in
\({\rm GeV}^{-2}\). It rejects integrations through a zero-width \(Z\)
or Higgs pole. A physical NLO prediction requires a virtual term
evaluated with the same masses and prescription.

For a separate exactly massless beam study, use
`masslessBeam.e.t.interference` or the other real components and
`sm_pair_photon.hpp`. This limit requires a different collinear
prescription. Its `scaled` function includes an additional
\(1-z^2\), and its numerical factory requires zero beam mass.

The [massive test](../../tests/checks/sm-two-mass-photon.cpp) checks
the symbolic projection, the soft signs and the narrow beam peaks. It
compares the Born and real squares, including the signed interference,
to [independent MadGraph values](../../tests/checks/ew-charged-pair-madloop/README.md).

## Check the radiation integral

After averaging over the azimuth, multiply the square by the two
emitter denominators squared. The remaining even angular polynomial
has degree at most four. HEPCAT integrates its moments analytically,
once for the beam and once in the recoiling pair frame. This retains
the electron mass in the narrow forward and backward cones. A separate
test uses photon rapidity and the Born orientation for the soft integral.

The [independent comparisons](../../tests/checks/ew-charged-pair-madloop/README.md)
use MadGraph for both the resolved photon and the two-body Born term.
To reproduce the original virtual mismatch in the full electroweak
MadLoop model, run

```sh
cmake --build "$b" --target test_sm_pair_radiation test_sm_two_mass_photon -j2
ctest --test-dir "$b" -R '^sm_(pair_radiation|two_mass_photon)$' --output-on-failure
"$b/test_sm_pair_radiation" models tests/checks/ew-charged-pair-madloop --madloop
```

The last command exits with failure for the recorded massive MadLoop
sample. The double pole vanishes after resolving the electron mass.
The remaining single pole is close to three times the Born square in
units of $\alpha/(2\pi)$. The installed loop model uses a massless
electron counterterm. The raw values are retained, with no offset
subtracted. Do not add the massless benchmark virtual term to this
real integral. The separate [matched photonic benchmark](SM-pair-virtual.md)
uses massive external fields for both pairs and verifies the pole cancellation.
