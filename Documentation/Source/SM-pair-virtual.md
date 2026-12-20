# Virtual and real photons with both fermion masses

For a massive charged lepton beam annihilating into a different charged
fermion pair, HEPCAT can sew one photon correction to the neutral
amplitude. The tree includes photon, $Z$ and Higgs exchange. Every
mass, the weak chiral couplings, the Yukawa couplings and the final
color multiplicity come from the elementary model. Keep the widths
zero. This calculation includes the on-shell photonic corrections to
the external fields and masses. It holds the electric charge fixed.
For the [closed fermion loops](SM-pair-closed.md), including fermionic
vacuum polarization, use `pairs --closed`. Purely weak bosonic loops
and QCD are separate.

## Get a formula

Run from the repository root. No scalar library is required for this part.

```sh
b=tests/results/photonic
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release
cmake --build "$b" --target hepcat-loop-formulas -j2
f="$b/hepcat-loop-formulas"
"$f" models sm photonic.e.t.-+-+.initial latex > "$b/incoming.tex"
"$f" models sm photonic.e.t.-+-+.loop mathematica > "$b/virtual.wl"
```

Use the physical order $e^-,e^+,t,\bar t$ for the signs of the four
helicities. Choose `tree`, `initial`, `final`, `boxes` or `loop`. The
last is the sum of the three virtual pieces for that spin assignment.
The incident particle defines the positive beam direction. `LoopS` is
the squared collision energy and `LoopCosTheta` is the scattering
cosine of the outgoing fermion. The expressions retain their model
parameters and integral functions. The Mathematica output is an
expression in HEPCAT notation, with unevaluated loop functions.

```cpp
#include "sm_pair_virtual.hpp"
#include "model.hpp"

void example() {
    using namespace hepcat::sm_loop;
    const hepcat::model sm("models",1,"SM",4);
    const auto f = sew_pair_virtual(sm,"e","t",{-1,1,-1,1});
    const auto tex = f.loop.latex();
    const auto wl = f.interference.mathematica();

    const auto in = model_ew_inputs(sm);
    const auto k = make_two_mass_photon(sm,"e","t",500.L*500.L,in);
    const auto v = evaluate_pair_virtual(k,.3L,in.scale);
    const auto h = v.helicity({-1,1,-1,1});
    const auto amplitude = h.initial.finite + h.final.finite + h.interference.finite;
    const auto interference = v.virt.finite;
    const auto rate = integrate_photonic_pair(k,in.scale,32);
    const auto pb = rate.inclusive*389379338.L;
}
```

`f.interference` and `h.interference` are the amplitudes joining the two
lines. `v.virt` includes $2\,\mathrm{Re}(\mathcal M_0^*\mathcal M_1)$,
summed over spins and colors and averaged over incident spins. It has
no flux or phase-space factor. The integrated result includes both.
The rate has units of $\mathrm{GeV}^{-2}$. Its `inclusive` member
adds the Born, finite virtual and finite real terms once. The real
integral includes all allowed photon energies. It rejects radiative
return through a zero-width pole. Use a larger quadrature order if the
integrated soft poles fail to cancel.

## Sew the correction

1. Join two photon ends on the same fermion line. Use the five
   [massive vertex factors](SM-pair-vertex.md) on each side at its
   own mass. The axial divergence gets the pseudoscalar factor.
   For $a_f=(g_{Lf}-g_{Rf})/2$ and $P_f$ the difference of the two
   scalar spinor products, the regular longitudinal term in the
   center-of-mass frame is $4a_i a_f m_i m_f P_i P_f/(s M_Z^2)$.
   Keeping only the transverse current would lose this term.
2. Join a photon between the lines. Each fermion spin sum leaves
   one mass or momentum insertion. Sum the two photon attachments
   at each neutral end before using its longitudinal identity.
   Charge commutes with the end, so the two inverse-link terms cancel.
   The axial mass terms survive. Include both relative line orderings.
   There are two products with two photons, four with a photon and a
   $Z$ and four with a photon and a Higgs. Interchanging two identical
   internal photons gives no extra factor of two.
3. The numerator is at most quadratic in the loop momentum. The same
   two-component contractions produce either symbolic coefficients
   or numerical weights. At fixed energy and angle the numerical code
   reuses the integral tensors across all sixteen spin projections.
   The virtual calculation does not read the soft pole of the real
   matrix element. Comparing them is an independent check.

`LoopPairJ0[m,s]` and `LoopPairJLog[m,s]` are twice the single pole
and twice the finite part of `soft_current_triangle(m*m,m*m,s,mu)`.
`LoopPairMassLog[m,s]` is $\log(\mu^2/m^2)$ and `LoopPairLog[m,s]` is
that logarithm plus $2+(s-4m^2)J_0/2$. `LoopEpsilon` denotes
$\epsilon$ in $4-2\epsilon$ dimensions. The
[coefficient integrals](SM-pair-integrals.md) `LoopPairD[i,j,...]`
have the six squared chord differences and four squared internal
masses in cyclic order. Indices $(0,0)$ select the scalar, $(i,0)$
a vector coefficient, $(-1,-1)$ the metric and $(i,j)$ a tensor
coefficient for $i,j>0$. In LaTeX, the corresponding subscripts are
$0$, $i$, $00$ and $ij$. The two vertex moments print as $J_0$ and
$J_{\log}$, and the logarithms as $L_m$ and $L$, respectively.
Each loop function carries its own Laurent
series, with the common $(4\pi)^\epsilon/\Gamma(1-\epsilon)$ removed.

## Run and verify

```sh
cmake -S csource -B "$b" -DHEPCAT_SM_PAIR=ON -DBUILD_TESTING=ON \
    -DCOLLIER_ROOT="$COLLIER_ROOT" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$b" --target hepcat-sm-loop test_sm_pair_vertex test_sm_pair_virtual -j2
"$b/hepcat-sm-loop" models pairs
ctest --test-dir "$b" -R '^sm_(model_pairs|pair_vertex|pair_virtual|pair_spinas|photonic_formula)$' --output-on-failure
```

The [SPINAS project](SM-pair-spinas.md) supplies the momentum interface.
Use its linked build for the virtual correction. Without COLLIER the
standalone build supplies the Born and [resolved photon](SM-pair-photon.md)
squares. With model 1, zero widths and $\mu=M_Z$, the rates in pb are

| Energy (GeV) | Born | Virtual finite | Real finite | Born plus photonic |
| ---: | ---: | ---: | ---: | ---: |
| 400 | 0.66769169 | 0.51483875 | -0.60870220 | 0.57382825 |
| 500 | 0.58428622 | 0.44629495 | -0.46251284 | 0.56806833 |
| 750 | 0.30300025 | 0.22770777 | -0.20517446 | 0.32553356 |

The [regression](../../tests/checks/sm-pair-virtual.cpp) evaluates
symbolic helicity amplitudes, tests all three soft cancellations and
compares with [MadLoop](../../tests/checks/ew-photonic-madloop/README.md).
The reference selects the same photon correction and uses massive
on-shell counterterms. At the electron mass, preserving the known
external invariant in the scalar integrals is important. We retain
the results with ordinary momentum input as well. For the electron
beam the largest finite difference divided by the Born square went
from $1.08\times10^{-5}$ to $1.50\times10^{-10}$ after preserving the
invariants. Keeping the mass logarithm at its requested precision in
the private reference build gave a maximum below $1.35\times10^{-14}$
over all 126 electron, muon and tau comparisons. The test of the
generated SPINAS project reads momenta directly and reached
$2.57\times10^{-14}$ on the 21 electron points with all three neutral
exchanges. These are pointwise virtual comparisons. For separate checks of the
virtual and real integrals, including a minimum final pair mass, see
[the electroweak rates](SM-pair-nlo.md).
