# Continued MadLoop numerators at the eight closed three-point vertices

These tests use the model 1 masses, zero widths, the Thomson charge,
diagonal quark mixing and real pole shifts. The two scales are $M_Z$
and $2 M_Z$. There is no real decay phase space. The comparison tests
complex on-shell projections using MadLoop's generated numerator code
and rational terms. It is not a MadEvent integration or a standard
real-momentum MadLoop run. The tensor reduction uses binary128 COLLIER.
Some HEPCAT projections also use this library.

## External states

The first leg is at rest with mass $M$. For the equal-mass daughters
of mass $m$ write $E=M/2$ and $k=+i\sqrt{m^2-E^2}$. In the all-outgoing
convention the momentum matrices are $-M{\bf1}$ and
$E{\bf1}\pm k\sigma_3$. This continues the physical square root from
$s+i0$. No complex conjugation of $k$ occurs in the dual. The two
orientations of the imaginary momentum give independent checks under
rotation by $\pi$ about $x$.

* The source axes for a Z are $z,x,y$. The daughter polarizations
  are $L=(k{\bf1}\pm E\sigma_3)/m$, $x=\sigma_1$ and $y=\sigma_2$.
  The order of the charged daughters is $W^-,W^+$. A scalar is s.
* For $t,\bar t$ put $f=\sqrt{E+k}$ and $g=m/f$. In the spin basis
  $(-,+)$ with columns $(0,1)^T,(1,0)^T$ the dual top has components
  $(g,f)$ and $(f,g)$, selecting the first or second pair according
  to its spin. The antitop has $(g,-f)$ and $(f,-g)$. Equal daughter
  spins select the $z$ component of a Z. Opposite spins select
  $(x+i h_t y)/\sqrt{2}$, with $h_t=\pm1$. The other Z projections
  vanish by rotation. We use one matching final color. The scalar
  current in the signed spinor comparison uses $+m/v$, so the h to
  top-pair rows carry one overall minus relative to the UFO. This
  convention applies equally to the Born, loop and local terms.

## Numerators and scalar integrals

[probe.py](probe.py) exports the processes with MG5_aMC 3.8.1 using
the same private Feynman-gauge UFO as [the open decays](../charged-decay-madloop/).
We keep its full $R_2$ terms. The stock ultraviolet terms for vanishing
light masses are excluded and replaced by an independent massive on-shell
calculation. The numbers below count the generated numerator products,
distinct integration groups and $R_2$ amplitudes. Diagrams merged by
MadLoop are included with their generated multiplicities and signs.

| Current | Numerators | Groups | $R_2$ |
| --- | ---: | ---: | ---: |
| hhh | 62 | 21 | 10 |
| hZZ | 54 | 19 | 10 |
| hWW | 58 | 35 | 13 |
| ZWW | 57 | 36 | 13 |
| h to top pair, EW | 27 | 11 | 4 |
| Z to top pair, EW | 26 | 11 | 4 |
| h or Z to top pair, QCD, each | 1 | 1 | 1 |
| ZZZ | 46 | 46 | 0 |
| Zhh | 44 | 44 | 0 |

[continued.f](continued.f) supplies complex external wave functions
directly to the generated multiple-precision code. All Born and rational
calls come from the generated amplitude file. The loop coefficients
come from the generated MP_COEF_CONSTRUCTION routine. Its only tree
weight is the conjugate Born factor used for interference. Setting
that factor to $1/N_c$, with $N_c=3$ for a top pair and 1 otherwise,
retains the signed amplitude even where the Born coefficient vanishes.
For ZZZ and Zhh the generated loop color matrix is the outer product
of the signed loop weights. The first bosonic weight is 1. We verify
the complete matrix before contracting it.

[moments.f90](moments.f90) uses the order, signs and masses of each
generated integration group. The loop origin is the last denominator
in MadLoop's order. It contracts the generated monomials through rank
three with the Cartesian bubble and triangle moments. A separate complex
loop momentum tests the monomial map against the generated polynomial
evaluator. When two equal masses meet a massless exchange we retain
the exact shell invariant before integration. Varying the IR pole
parameter independently of the ultraviolet coefficient separates
the two poles. Scalar integrals take the upper rim.

## Proper terms and subtractions

[projections.csv](projections.csv) records complex coefficients in GeV.
The proper finite term already includes the exact generated local $R_2$
amplitude, which is also listed separately. It is never added twice.
The UV and IR coefficient columns multiply $1/\epsilon-\gamma_E+\log(4\pi)$.
The CT columns come from the [massive counterterms](../charged-boson-madloop/boson_pair.py)
and [chiral field and coupling shifts](../charged-decay-madloop/decay_shifts.py).
For a Higgs source and $H=M_h^2$, $X=M_V^2$, the variations relative
to the tree are
\[
 \frac{\delta H+\delta t/v}{H}-\frac{\delta v}{v}+\frac32\delta Z_h,
 \qquad
 \frac{\delta X}{X}-\frac{\delta v}{v}+\frac12\delta Z_h+\delta Z_V
\]
for hhh and hVV, respectively. For ZWW we vary $g c_W$, add the
three external half residues and the photon admixture
$s_W\delta Z_{AZ}/(2c_W)$. For the open top line we apply the chiral
variations at fixed spinors. The external column restores the
[absorptive convention](../charged-decay-madloop/residues.md):
$i\,\mathrm{Im}(\delta Z_L^F-\delta Z_L^U)$ times the left Born
current for Z, or half that coefficient times the scalar Born
term for h. Raw and converted answers can thus be recovered.

For example, the hhh proper finite term is
$47.10899191118013-0.00003158014326337 i$ at $\mu=M_Z$, of which
$13.64451568663369$ is $R_2$. The local shift is $-39.39212326685158$.
Only the sum is compared across the two prescriptions for virtual
massive vectors. For ZWW the $xLy$ tree and local terms vanish and
the virtual amplitude is $-0.03822495058663338+0.10909388003753151 i$.
ZZZ and Zhh cancel to less than $10^{-32}$ GeV after summing nonzero
products. At the two scales the total finite terms differ by
$\log 4$ times their infrared poles. Across all 184 rows the largest
UV residual is below $3.56\times10^{-15}$ GeV and the largest
scale residual is below $7.11\times10^{-15}$ GeV.

[check.cpp](check.cpp) links to hepcat_sm_pair. It checks signed
HEPCAT coefficients and the assembly of all 184 rows. The largest
absolute differences for Born, UV, IR and finite terms were respectively
$8.54\times10^{-14},5.27\times10^{-14},2.11\times10^{-12}$ and
$6.46\times10^{-12}$ GeV. These are finite numerical comparisons.

## Reproduction

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath, GNU Fortran and binary128 COLLIER. Set MG5 and UFO to
absolute paths. Run from the checkout root.

~~~sh
root="$PWD"
bash csource/qed_nlo/build-collier-quad.sh "$MG5" "$root/tests/results/closed-quad"
col="$root/tests/results/closed-quad/COLLIER-1.2.9"
work=$(mktemp -d "$root/tests/results/closed-higgs.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/closed-higgs-madloop/probe.py" "$MG5" "$UFO" "$col"
cmp projections.csv "$root/tests/checks/closed-higgs-madloop/projections.csv"
~~~

Use --reuse in an existing generated directory to rebuild and rerun all
ten probes or --replay to reread the twenty saved group logs. Regeneration
does not depend on the stored CSV. Last digits can differ across platforms.
