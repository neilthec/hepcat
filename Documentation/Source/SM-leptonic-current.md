# Lepton scattering through a charged current

The six ordered choices $i\ne j$ among the electron, muon and tau give
$\nu_i\ell_i^+\to\nu_j\ell_j^+$. Use the names of the two charged
particles in model 1, for example `e` and `m` for an incident positron
and outgoing antimuon. Neutrinos have helicity $-1/2$. Both helicities
of each massive antilepton contribute. This gives 24 complex amplitudes.

Using both antiparticle names, such as `E` and `M`, gives a further
24 spin amplitudes for $\bar\nu_i\ell_i^-\to\bar\nu_j\ell_j^-$.
The two antineutrinos have helicity $+1/2$. On each open line the
charged particle now precedes the neutral antiparticle, which reverses
the charged links at the two ends. Orient both lines this way before
contraction. The scattering angle is unchanged because both three-momenta
defining it reverse. The result is returned with the neutral legs first
in each pair, in the same order as the positive current.

## Sewing two different lepton doublets

Take $p_1$ and $p_2$ incoming, $p_3$ and $p_4$ outgoing. In their
center-of-mass frame the neutrinos have energies

$$
 k_i=\frac{s-m_i^2}{2\sqrt{s}},\qquad
 k_j=\frac{s-m_j^2}{2\sqrt{s}}.
$$

Take the first neutrino along the positive third axis and the other in
the scattering plane with positive first component. The two component
weights on each antilepton are $s^{1/4}$ and $m/s^{1/4}$, with their
order and signs fixed by helicity. At $z=\cos\theta$, the cosine
between the neutrinos, the remaining invariants are
$t=-2 k_i k_j(1-z)$ and $u=m_i^2m_j^2/s-2 k_i k_j(1+z)$.

Order the first current as an antilepton row and a neutrino column,
and the second as a neutrino row and an antilepton column. Write
$[2|X|1\rangle$ and $[3|X|4\rangle$ for the resulting chiral
products. Let $K=p_1+p_2$ be the two by two momentum matrix. Contract
the two vector ends by the spin sum, which gives the double bracket
$2[23]\langle14\rangle$ in this ordering. The tree result can be
written as

$$
 \frac{g^2}{s-M_W^2}
 \left(2[23]\langle14\rangle
       -\frac{[2|K|1\rangle [3|K|4\rangle}{M_W^2}\right),
 \qquad g=\frac{e}{\sqrt{2}\,s_W}.
$$

Here the spin brackets denote determinants of the indicated external
rows and columns. The sign convention gives
$-g^2s(1+z)/(s-M_W^2)$ for $-+-+$ in the zero-mass limit.
Separate the part transverse to $K$ by subtracting the momentum
product divided by $s$. The remaining parallel coefficient is
$-g^2/(s M_W^2)$ times the product. It survives when both currents
have a mass difference and enters the doubly suppressed amplitude.

Use the same two projections for the sewn two-point insertion and
for each corrected end. Include half of each external left-handed
residue and the real on-shell parameter shifts. For the four-corner
products the planner reads all four species from model 1. Join adjacent
two-component spinors by the internal mass or momentum. On a
longitudinal contraction the terms proportional to the inverse of
either adjacent link cancel that link exactly. The implementation
retains both shorter products and their common subtraction. The
remaining moments use the actual external masses in cyclic order,
including the charged mass on each side of the photon. The same
contractions describe the exchanged term in
[neutrino annihilation](SM-neutral-pair.md) with different external
rows, one exchange sign and spacelike momentum transfer.

## Symbolic and numerical use

`sew_leptonic_current(sm,"e","m",{-1,1,-1,1})` gives `born` and `loop`
with ordered masses $0,m_e,0,m_\mu$. The signs in the command below
give twice the physical helicities. Set `build` to the HEPCAT build
with `HEPCAT_SM_PAIR=ON` and `SPINAS_ROOT` to the SPINAS source tree.

```sh
"$build/hepcat-loop-formulas" models sm leptonic.e.m.-+-+.loop mathematica
"$build/hepcat-loop-formulas" models sm leptonic.e.m.----.loop latex
"$build/hepcat-loop-formulas" models sm leptonic.E.M.+-+-.loop latex
dir=tests/results/leptonic-current
"$build/hepcat-sm-loop" models leptonic-current --spinas "$dir"
cmake -S "$dir" -B "$dir/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$dir/build"
"$dir/build/pair-run" models e m 500 0.4
"$dir/build/pair-run" models E M 500 0.4
ctest --test-dir "$build" -R 'sm_leptonic_current|sm_pair_exchange' --output-on-failure
```

The export writes 48 pairs of Born and loop formulas in Mathematica
and LaTeX. Its linked SPINAS process accepts four momenta in physical
order or `set_kinematics(s,z)`. It evaluates the symbolic projections
through HEPCAT and the same tensor integrals. `amp(h)` returns a
signed Born and the complex loop coefficients. `amp2()` averages the
Born square over the two incoming charged-lepton spins. `result().virt`
uses the same average of $2B^*V$. Widths vanish. Avoid the pole and
the exact forward and backward directions.

## Checks

For each spin compare the signed output with the independent
[reference](../../tests/checks/leptonic-current-reference) and
$2B^*V$ with [MadLoop](../../tests/checks/leptonic-current-madloop).
The two kinematic points are $(\sqrt{s},z)=(500,0.4),(800,-0.27)$ in
GeV, each at $M_Z$ and $2M_Z$. Retain the original MadLoop tables
alongside the precision replay that restores external mass squares.
The comparisons use the Born for each helicity, including the
doubly mass-suppressed one. Check UV cancellation, the scale
variation and the infrared pole independently,

$$
 \frac{V_{\rm IR}}{B}=\frac{\alpha}{2\pi}(\chi\coth\chi-1),\qquad
 \cosh\chi=\frac{m_i^2+m_j^2-t}{2m_i m_j}.
$$

The pole remains in the virtual result. Real radiation is required for
a cross section. For example, `hepcat-loop models Ne e nm M --require-crossing
--spinas tests/results/negative-muon` selects the antineutrino and
electron beams. See the [integrated comparisons](../../tests/SM-1-loop-inventory/scattering/inverse.md).
Leptonic decays are outside this comparison.
