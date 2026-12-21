# Fermion decays at one loop

The [decay current](../../csource/sm_decay_current.hpp) projects the
one-loop electroweak current, and the QCD current when present, onto
the two spinors of a physical decay. Read the elementary model. No
factorization amplitudes or comparison files enter the calculation.

## Example

~~~cpp
#include "model.hpp"
#include "sm_decay_current.hpp"
#include <iostream>

int main() {
    using namespace hepcat::sm_loop;
    const hepcat::model sm("models",1,"SM",4);
    const auto f = sew_decay_current(sm,"t","b","W+");
    const auto a = decay_current_helicity(f,sm,-1,0);
    std::cout << a.born.plain_text() << '\n'
              << a.ew.latex_compact() << '\n'
              << a.qcd.mathematica_compact() << '\n';

    const auto x = evaluate_decay_current(f,sm);
    std::cout << x.born << ' ' << x.ew_pole << ' ' << x.ew_finite << ' '
              << x.qcd_pole << ' ' << x.qcd_finite << '\n';
}
~~~

Link against `hepcat_sm_loop`. Run from the checkout root. The first
label is the physical parent. For a boson decay supply the outgoing
fermion first and its outgoing antiparticle partner second. For a top
or antitop decay supply the bottom or antibottom first and the W
second. Both spin arguments are **twice the physical outgoing
helicities**. In the example the first daughter has helicity $-1/2$
and the W is longitudinal. The three symbolic expressions carry mass
rules in parent, first daughter, second daughter order.

The channel list `decay_current_channels(sm)` comes from the
mass thresholds and cubic vertices in the model. It requires at least
one massive fermion. In model 1 the open channels are

| Parent | Daughter pairs | EW channels | With QCD |
|---|---|---:|---:|
| $h$ | $e,\mu,\tau,u,d,s,c,b$ and their antiparticles | 8 | 5 |
| $Z$ | The same charged fermion pairs | 8 | 5 |
| $W^+$ | $\nu_e e^+,\nu_\mu\mu^+,\nu_\tau\tau^+,u\bar d,c\bar s$ | 5 | 2 |
| $W^-$ | Charge conjugates, listing the fermion first | 5 | 2 |
| $t,\bar t$ | $bW^+,\bar bW^-$ | 2 | 2 |

There are 104 daughter spin pairs. [Angular momentum](SM-decay-selection.md)
excludes 20. The chiral neutrino daughters each have one helicity.
Neutrino pairs and loop-induced decays need different projections.

## Projection

Take the first daughter along the positive spin axis in the parent
rest frame. For parent mass $P$ and daughter masses $m,t$ define

$$
k=\frac{\sqrt{(P^2-(m+t)^2)(P^2-(m-t)^2)}}{2P},\qquad
f=\sqrt{\sqrt{m^2+k^2}+k}.
$$

Use $m/f$ for the small component. This gives zero directly for a
massless chiral spinor. Let $h$ be twice the first helicity. Set
$(l,r)=(f,m/f)$ for $h=-1$ and $(m/f,f)$ for $h=1$. For an outgoing
antifermion of mass $M=t$, use $g=\sqrt{\sqrt{M^2+k^2}+k}$. Its two
components $(u,v)$ are $(g,-M/g)$ for twice-helicity $j=1$ and
$(M/g,-g)$ for $j=-1$.

Let $L,R$ be the two primary coefficients and $L_p,R_p$ the two
coefficients multiplying the momentum insertion of the massive current.
The scalar projection is $ruL+lvR$ when $h=j$ and zero otherwise.
For a vector parent the two projections are

$$
\mathcal M_{hj} =
\begin{cases}
 h(luL-rvR)-k(ruL_p+lvR_p), & h=j,\\
 \sqrt{2}(luL-rvR), & h\ne j .
\end{cases}
$$

For a decaying fermion of mass $M=P$, the second spinor is at rest
and $u=v=\sqrt{M}$. The outgoing vector has mass $V=t$. With its
ordinary helicity $\lambda$ the result is

$$
\mathcal M_{h\lambda} =
\begin{cases}
 \big[k(luL+rvR+M(ruL_p+lvR_p))
       -h\sqrt{V^2+k^2}(luL-rvR)\big]/V, & \lambda=0,\\
 \sqrt{2}(luL-rvR), & \lambda=h,\\
 0, & \lambda=-h .
\end{cases}
$$

The identity mixing matrix and real couplings of model 1 allow the
antitop calculation to use the same current with both spins reversed.
The absorptive loop parts keep the same continuation.

The invariant substituted into the loop functions is the boson mass
squared in every case, including top decay. The weak coefficients include
their parameter and field shifts. For neutral decays the separate
photon term is included once. QCD is a separate correction. The exact
expressions retain the scalar loop functions, field shifts and dimensional
regulator. They specify amplitudes before squaring or averaging.

## Numerical values

The default evaluation uses `model_ew_inputs(sm)` and, for quarks,
$g_s^2/(4\pi)$ computed from the model. To vary the common scale,
supply `ew_inputs` and $\alpha_s$ explicitly.

For each entry of `x.helicities`, use `ew.tree` as the common tree
amplitude $B$. The complex `uv`, `ir` and `finite` components in each
sector multiply the same external spinors. The overall phase is arbitrary
for each daughter spin pair. The result does not fix coherent phases
between different pairs. The parent spin along this axis is the
difference of the two daughter helicities.

The sum of `weight` times $|B|^2$ gives `x.born`. For each sector
the pole and finite columns use the corresponding weighted sum of
$2\operatorname{Re}(B^*\mathcal M_1)$. The weights are $N_c$ for the
scalar, $N_c/3$ for a vector, and $1/2$ for the top or antitop.
There is no phase-space factor. The virtual terms have infrared poles.
A physical decay rate requires real radiation as well. This calculation
skips that integration. The older `evaluate_massive_current` still
integrates by default. Setting `massive_current_options::virtual_only`
to true leaves both widths and the real contribution zero.

## Symbolic and numerical exports

~~~sh
build="$PWD/tests/results/loop-build"
out="$PWD/tests/results/charged-example"
cmake -S csource -B "$build" -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" --target hepcat-loop-formulas hepcat-sm-loop -j1
"$build/hepcat-loop-formulas" models sm current.Z.b.B.-1.1.ew latex
"$build/hepcat-loop-formulas" models sm current.t.b.W+.-1.0.qcd mathematica
"$build/hepcat-sm-loop" models charged-decays --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" -j1
"$out/build/charged-run" models
~~~

Set `SPINAS_ROOT` to the SPINAS installation. The generated project
links to HEPCAT. `helicities.tsv` lists the 104 ordered spin pairs.
The formula directory contains a Born and an electroweak expression
for each pair plus 68 QCD expressions, 276 of each output format
in total. The numerical client evaluates the loops once per channel
and scale. A direction spinor rotates the parent from the decay
axis to the requested spin axis. A spin-one rotation uses the
symmetric product of two such spinors. The phase of a given
daughter spin pair is common to all parent spins and coupling orders.

## Tests

From the repository root

~~~sh
build=tests/results/loop-build
cmake -S csource -B "$build" -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" --target test_sm_decay_current -j1
"$build/test_sm_decay_current" models
"$build/test_sm_decay_current" models --reference tests/checks/charged-decay-reference/reference.csv
"$build/test_sm_decay_current" models --weak tests/checks/charged-decay-reference/weak.csv
"$build/test_sm_decay_current" models --madloop tests/checks/charged-decay-madloop h
"$build/test_sm_decay_current" models --native tests/checks/charged-decay-madloop h
~~~

The first invocation checks the symbolic Born amplitude against
the numerical projection for every spin pair, sums the electroweak
terms, checks the virtual photon pole against the integrated real pole,
and compares the QCD terms with an independent spin sum of the same
coefficients. It also inserts numerical chiral and QCD coefficients
into the symbolic spin projection and checks the complex result for all
physical daughter spins. The second and third invocations read 156
and 120 independent Feynman coefficients, respectively, at the two
scales $M_Z$ and $2M_Z$. The phase is set by the Born amplitude,
including its sign. The test retains the imaginary parts.

The MadLoop comparison uses $2B^*V$, including the imaginary part
where the Born projection is nonzero. The angular checks use the
spin of the parent along the fixed axis, at polar cosines 0.60 and
$-0.27$. MadLoop provides the bare vertex and local rational terms.
The on-shell shifts for the charged masses are calculated independently.
The matched comparison restores the external mass-shell invariants at
the scalar integral interface. The final command reports the separate
residuals obtained with native rounded scalar inputs. It is a diagnostic
and does not certify those residuals. Select the parent group with the
last argument, `h`, `z`, `w` or `t`. Each comparison requires its own
averaged and polarized CSV files. A missing file stops the test.

### Complex top residue

There is an additional check for a decaying fermion. In model 1 only the
top has an open charged weak cut. With real on-shell field shifts the
imaginary part of the vertex depends on the external-field convention.
We keep those raw values in the reference tables. For a left-handed
charged current, the absorptive part of the external field shift is

$$
d_L=\operatorname{Im}\left[
 L(m^2)+m^2\left(L'(m^2)+R'(m^2)\right)+2m S'(m^2)
\right].
$$

Here $L,R$ multiply the momentum and $S$ is the mass term in the weak
two-point function. We use the sign convention of `fermion_loop`.
The derivative is with respect to the squared external momentum.
HEPCAT evaluates this quantity directly by sewing the two-point
function. The independent reference values for both conventions are in
`charged-decay-madloop/residues.csv`. For a parent of mass $m$, partner
mass $n$ and $x=m^2-n^2-M_W^2$, the difference between the reference
and sewn residues for $m>n+M_W$ is

$$
d_L^{\rm ref}-d_L^{\rm sewn}
=\frac{\alpha x\sqrt{x^2-4n^2 M_W^2}}
       {8s_W^2 M_W^2 m^2}.
$$

It vanishes below threshold. The test checks this discontinuity and the
individual sewn residues for all nine charged fermions. It then adds
$i d_L B/2$ to each side's virtual amplitude $V$ before comparing the
complex $2B^*V$. In model 1 the top residue difference is
$0.0122429263969$. It is the same for the charge conjugate channel.
This correction leaves the cross section and every pole coefficient
unchanged. The signed comparison to `weak.csv` retains real field shifts
on both sides. The overall complex agreement is a check in the stated
convention for an external unstable particle.
