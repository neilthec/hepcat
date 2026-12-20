# Closed fermions in charged vector pair production

These tables check the contribution of closed fermion loops to
$e^-e^+\to W^-W^+$. The external $W$ particles are stable. This is the
Born result and one **subset** of the electroweak correction. It does not
include boson loops, open fermion lines inside a loop, real emission,
top or vector decays, or QCD. The tables are independent of HEPCAT's
calculation. They use no HEPCAT matrix element, subtraction or integral.

## Reading the tables

We use the model 1 masses from [the massive beam
example](../ew-charged-pair-madloop/physical.py), with diagonal quark
mixing, zero widths and $e=0.31333$ defined in the Thomson limit.
$M_W=80.385$ GeV, $s_W=0.474$ and $\mu=M_Z=M_W/\sqrt{1-s_W^2}$.
Each Yukawa mass equals the corresponding pole mass. The input charge
and masses are held fixed when we change $\mu$.

* `helicity.csv` contains 648 fixed-helicity points. The first two
  helicities refer to the incoming electron and positron and the last
  two to the outgoing $W^-$ and $W^+$. They are twice the physical
  helicities. We define $z=\cos\theta$ between the electron and the
  $W^-$. The beam label `e` uses the model mass of 0.0005 GeV.
  For `x` we set the electron pole and Yukawa masses to 35 GeV on both
  open and closed lines. This tests terms that are very small at the
  physical beam mass.
* `averaged.csv` contains the 18 corresponding incident spin averages
  summed over the final spins. We call MadLoop to calculate these
  independently of its fixed-helicity mode. The driver checks that
  the 36 individual contributions sum to four times the average.
* `rates.csv` gives angular integrals only for the physical beam.
  The energies are in GeV and the cross sections in pb. The last
  column is the Born cross section plus the closed-fermion correction.

The pointwise results have no flux or phase space. For each spin state
we report $|B|^2$ in `born`. The double pole, bare single pole and bare
finite part are the coefficients of $2\operatorname{Re}(B^*V)$ with
the common pole normalization removed. The finite coefficient includes
the native MadLoop rational terms. The two `ct_` columns are the
on-shell subtractions. The last three columns give the remaining single
pole, the finite real interference and $2\operatorname{Im}(B^*V)$.
An interference cannot determine a loop amplitude if the tree vanishes.

## Independent loop and subtraction calculations

The driver starts from a private copy of MG5_aMC 3.8.1 and the
[loop_qcd_qed_sm model](../sm-loop-madloop/README.md). It selects
internal loops containing only fermions, with two or more links, in
Feynman gauge. MadLoop generates four Born contributions,
196 loop contributions (plus two equivalent ones) and 84 rational
terms. Off-diagonal quark transitions have zero weight at the chosen
parameters. The neutral exchange includes the Higgs contribution.
The massless light-flavor assumptions of the supplied UV terms are
inappropriate for this test. We omit them and compute the massive
counterterms separately.

We evaluate the loop amplitudes with quadruple-precision CutTools
integrands, both propagator orders, and no helicity filter. We lower
the OneLOop on-shell threshold to $10^{-9}$ GeV$^2$ after initialization.
Every evaluated point must have status 120. To check the imaginary
part we compile a second executable. We change the projection of
the finite reduction result **and** the projection of the local
rational sum. Changing only the first would add a real rational
correction to the imaginary part.

We use [the real mass and charge
subtractions](../ew-fermion-pair-madloop/README.md) with the same six
fermion doublets as in the loop amplitudes. We hold the physical
momenta and external polarizations fixed. Set $w=M_W^2$, $q=M_Z^2$ and
$h=M_h^2$. Write

$$
 d_c=\frac{\delta w}{w}-\frac{\delta q}{q},\qquad
 d_s=-\frac{c_W^2}{s_W^2}d_c,\qquad
 d=2\frac{\delta e}{e}-\operatorname{Re}\Sigma'_W(w).
$$

The last term in $d$ comes from the two external $W$ particles, one
half from each. We evaluate the derivative of the real transverse
self-energy using its parameter moments, holding couplings fixed.
The one-point subtraction cancels the explicit tadpoles.

For the four tree contributions $B_\gamma,B_Z,B_h,B_\nu$ from
MadGraph, isolate $B_{Z,c}$ by setting the second electron coupling
`GC_77` to zero in the Born call. Only $B_{Z,c}$ contains the product
of couplings proportional to $c_W^2/s_W^2$ apart from the common $e^2$.
The remaining part of $B_Z$ contains no mixing-angle dependence. This
gives the counterterm

$$
 \delta B = d B_\gamma
 +\left(d+\frac{\delta q}{s-q}\right)B_Z
 +(d_c-d_s)B_{Z,c}
 +\left(d-d_s+\frac{\delta h}{s-h}\right)B_h
 +(d-d_s)B_\nu .
$$

The Fortran probe evaluates the real projection onto $B$ separately
for each of these five terms. We form the interference with this
variation once for the pole and again for the finite part. The
on-shell shifts are real. Over all fixed-spin and averaged checks
the largest residual UV pole divided by the corresponding averaged
tree square was below $2.05\times10^{-16}$. Double poles vanished.
Doubling $\mu$ changed the sum of the virtual and counterterm parts
by less than $6.39\times10^{-16}$ in the same units.

## Angular integration

For the incident and outgoing speeds $\beta_e$ and $\beta_W$ we use

$$
 \sigma=\frac{\beta_W}{32\pi s\beta_e}
 \int_0^1 6x^2\,dx\,
 \left[\overline{|B|^2}+2\operatorname{Re}\overline{B^*V}\right]_{z=1-2x^3}.
$$

The variable $x$ resolves the forward peak. We sum all spins and
divide by four for the initial average. The conversion factor is
$389379338$ pb per GeV$^{-2}$. Use the 96-point result in each channel.
The 24- and 48-point entries illustrate the sensitivity to the angular
quadrature. Each of the 504 grid points calls the native MadLoop
spin average and an independent evaluation of the tree variation.
We repeat the integration reversing the reduction order. There is
no interpolation or angular cut.

At 750 GeV, moving from 24 to 48 nodes changes the sum by
$5.21\times10^{-5}$ of the Born rate. Moving from 48 to 96 nodes
changes it by $2.00\times10^{-9}$ in these units. These differences
measure the observed convergence of the quadrature.

## Reproduction

Use the [same MG5_aMC and UFO installation](../sm-loop-madloop/README.md)
as the other electroweak checks, GNU Fortran, Make, a C++ compiler,
Python 3.9 or later, NumPy and mpmath. Run from the repository root
with absolute paths without spaces.

```sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/ew-ww-madloop"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/ww-loop.XXXXXX")
cd "$work"
python3 "$ref/ww.py" "$MG5" "$UFO"
```

The working directory must be empty for the initial generation.
Use `--reuse` to retain the generated standalone project on a subsequent
run. To repeat the subtractions and integrations using the saved
`ww-*.raw` records, run the same command with `--replay`. Both modes
write the three CSV files in the current directory.
