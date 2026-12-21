# Elastic scattering of charged leptons

For a lepton and its antiparticle of the same flavor the two fermion
pairings must be added coherently. Model 1 gives three elastic processes
$e^-e^+$, $\mu^-\mu^+$ and $\tau^-\tau^+$. Keep all sixteen spin
assignments for each process, including double helicity flips.
Both incoming and outgoing pairs are ordered particle, antiparticle.
The scattering angle refers to the two particles.

## Crossing the spinors

Write $p_1,p_2$ incoming and $p_3,p_4$ outgoing, with
$s=(p_1+p_2)^2$, $z=\cos\theta$ and $p^2=s/4-m^2$ for the squared
spatial momentum. The direct pairing has spinor rows and columns
$(2,1)(3,4)$. Interchange the two rows to obtain $(3,1)(2,4)$.
For the second pairing use

$$
 K=p_1-p_3,\qquad K^2=t=-2p^2(1-z),\qquad
 u=-2p^2(1+z).
$$

The momentum matrices on the columns are still $p_1,-p_4$. The row
matrices are now $p_3,-p_2$. The direct four-link products with the
other invariant $t$ or $u$ therefore use $s$ or $u$ in the exchanged
order. All four external spinors keep their original physical momenta
and phases. This avoids taking a square root of a negative invariant
when constructing the wave functions.

For example, the product of two divergences in a massive $Z$
exchange enters its numerator as

$$
 -\frac{[3|K|1\rangle [2|K|4\rangle}{M_Z^2} .
$$

In annihilation the matrix $K$ is proportional to the identity, which
reduces this to a product of temporal projections. In the exchanged
pairing use the actual $K$ and its adjugate on the opposite chirality.
Similarly the momentum insertion at either end uses the momentum at
that end minus $K/2$. This applies also to external-field shifts.

The elementary interaction table supplies the two ends, the allowed
fermion and boson products, and the closed insertions. Use the same
orientation for every one-loop term, including the shorter products
from longitudinal contractions. Evaluate the photon vertex moments
at the invariant of their own pairing. At $s>4m^2$ they have a cut,
while the $t<0$ moments are real. Include one fermion exchange sign
at assembly,

$$
 B=B_s-B_t,\qquad V=V_s-V_t.
$$

The virtual coefficient for one spin is $2B^*V$. Equal masses do
not remove either interference between the two orders.

## Use and checks

`sew_elastic_pair(sm,"e",{-1,1,-1,1})` returns `direct_born`,
`exchange_born`, their sum `born`, and `direct`, `exchange` and `loop`
for the virtual terms. The exchange entries already have their minus
sign. `elastic_pair(sm,"e",in).evaluate(s,z)` gives all signed spin
coefficients, the Born square and the complex interference. Spin sums
average over the two incoming spins on each leg. Use a build with
`HEPCAT_SM_PAIR=ON` and set `SPINAS_ROOT` to the matching source tree.

```sh
"$build/hepcat-loop-formulas" models sm elastic.e.-+-+.loop mathematica
"$build/hepcat-loop-formulas" models sm elastic.m.--++.exchange latex
dir=tests/results/elastic-pair
"$build/hepcat-sm-loop" models elastic-pair --spinas "$dir"
cmake -S "$dir" -B "$dir/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$dir/build"
"$dir/build/pair-run" models e 500 0.4
ctest --test-dir "$build" -R sm_elastic_pair --output-on-failure
```

The linked SPINAS client accepts either four physical momenta or
`set_kinematics(s,z)`. Fixed spins refer to the center-of-mass frame
with the outgoing lepton at positive first component. The export also
writes the Born and virtual formulas for all 48 assignments as both
LaTeX and Mathematica. Widths vanish. Exclude the exact poles and
angular endpoints.

The tests compare the [signed reference](../../tests/checks/elastic-pair-reference)
and [MadLoop](../../tests/checks/elastic-pair-madloop) at
$(\sqrt{s},z)=(500,0.4)$ and $(800,-0.27)$ in GeV, at $M_Z$ and
$2M_Z$. The fixed-spin comparisons normalize to each helicity
separately. The MadLoop tests retain the original data alongside the
replay with the external mass squares restored.

For each spin the infrared coefficient relative to Born is
$\alpha(D_s+D_t-D_u)/\pi$, with
$D_x=(\chi_x-i\pi\,\delta_{xs})\coth\chi_x-1$,
$\cosh\chi_s=s/(2m^2)-1$ and $\cosh\chi_{t,u}=1-(t,u)/(2m^2)$.
The tests check this coefficient, UV cancellation and the change
in the finite term under scale variation. These are virtual
amplitudes. A physical inclusive rate also needs real radiation.
