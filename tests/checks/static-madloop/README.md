# Static moments from MadLoop vertices

The [table](moments.csv) contains the complex Pauli form factors at
zero transfer for nine charged fermions and the gluon contribution
for the six quarks. The normalization is relative to $eQ_f$. Masses
are in GeV. The electroweak column includes the virtual photon.
The gluon columns are zero for leptons by color. The top is evaluated
on its real mass shell above the $bW$ threshold. Its absorptive part
is retained.

These are numerical extrapolations of MadLoop vertex projections.
There is no real nonzero momentum for an on-shell $f\to f\gamma$
decay. We instead calculate elastic scattering with a distinguishable
spectator and a virtual spacelike photon. No HEPCAT amplitude, static
value or weak form factor enters this calculation.

## Spin projections

The target moves along $+z$, the spectator along $-z$, and both
reverse direction. Their common momentum magnitude is $k$, so
$q^2=-4k^2$ and $\tau=k^2/m_f^2$. At fixed spin axis the electric
matrix element is diagonal, hence the two physical helicities flip.
The transverse magnetic matrix element flips both spins, preserving
both helicities. There are four electric choices and two magnetic
choices. The latter have equal incoming helicities. The other ten
Born projections vanish. The program checks that the ratio of mean
magnetic to electric Born squares is $(2\tau m_f/m_{\rm spectator})^2$.

For each nonzero helicity divide the complex interference $2B^*V$
by $2|B|^2$, then average parity partners within each sector. This
removes the parity-odd current. Write these two averages as $\delta G_E$
and $\delta G_M$. The two spin contractions give

$$
\delta G_E=\delta F_1-\tau F_2,\qquad
\delta G_M=\delta F_1+F_2,\qquad
F_2=\frac{\delta G_M-\delta G_E}{1+\tau}.
$$

The common charge and soft factors drop out. As a check on normalization
the virtual-gluon form factor agrees at every sampled transfer with

$$
\frac{C_F g_s^2}{8\pi^2}
\frac{\operatorname{asinh}\sqrt\tau}{\sqrt{\tau(1+\tau)}} .
$$

## Independent amplitudes

Use MG5_aMC 3.8.1 and the [electroweak UFO](../sm-loop-madloop/README.md).
We use [model 1](../../../models/vars1.mdl) pole and Yukawa masses,
zero widths, unit quark mixing, $g_s=1.117$ and $\mu=M_Z$.
For QCD take the original model and an electron spectator with neutral
weak and Higgs exchange excluded. The correction is automatically on
the produced quark line. There is one Born term, one loop, one rational
term and four UV terms.

For the electroweak calculation we use a private UFO copy. Only the
auxiliary spectator loses the three vertices involving a Z, neutral
Goldstone or Higgs. The target uses the original photon, Z, Higgs,
W and associated scalar interactions. In particular no internal
weak boson is excluded. We retain only triangle loops with a photon
and the two target ends attached. No box, spectator or vacuum
correction is selected. All generated rational terms are retained.
Local UV shifts to a neutral vertex are charge or axial currents and
cancel in the Pauli projection. The electroweak probe omits them.
There are 22 loops and 4 rational terms for a quark and 8 loops and
2 rational terms for a lepton.

The charged targets occupy the massive top, bottom and tau slots.
For charged currents we set both members of each target doublet to
the requested masses. No other quark flavors contribute with unit
mixing. The electron target uses the tau slot with the electron mass,
so there is no exchange with the spectator.

## Precision and scope

[transfers.csv](transfers.csv) keeps both reductions. Native CutTools
with the multiple-precision integrand gives stable top projections but
issues instability warnings for the electron and the two lightest
quarks even when the final status is 120. The warning count refers
to the entire scan for the indicated target and sector. These native
numbers are retained as diagnostics.

All entries of the main table use the same alternative reduction.
The [bridge](tensor.f90) calls the generated MadLoop numerator in
binary128, recovers its constant, linear and quadratic terms by exact
degree-two interpolation, and checks a further momentum. It uses the
shifts and masses supplied by MadLoop. The two external invariants
of a photon or gluon triangle are set equal to the corresponding
internal squared mass when they already agree to $10^{-8}$ GeV$^2$.
The bridge contracts the coefficients with the Cartesian triangle
moments of [COLLIER](https://arxiv.org/abs/1604.06792) in binary128.
MadLoop supplies the local rational terms, Born contractions and spin
and color weights. We change the final projection in a separate build
to measure the imaginary interference. The maximum residual single
pole across 105 transfers is $8.41\times10^{-15}$. The absence of a
double pole follows for these massive external fermions and is built
into the tensor bridge.

Each scan starts at $\tau=0.04$ and halves six times. The top
electroweak scan starts at $2\times10^{-5}$ to resolve the lighter
partner scale. A degree-six extrapolation uses all seven values.
The spread columns give the absolute difference between the two
overlapping six-point extrapolations. They diagnose convergence
without assigning a statistical error. The maximum absolute difference
from the [direct static integrals](../static-magnetic-reference/README.md)
is below $5.40\times10^{-14}$ for the complex electroweak result
and $8.10\times10^{-15}$ for QCD. Agreement of the total does not
resolve each very small weak contribution for the lightest fermions.

## Reproduction

Use Python with mpmath and the prerequisites in the [MadLoop
guide](../sm-loop-madloop/README.md). Set MG5 and UFO to absolute
paths. The [script](probe.py) works in an empty temporary directory,
on private copies. Supply an existing binary128 COLLIER tree or build
one with the first command.

~~~sh
root="$PWD"
bash csource/qed_nlo/build-collier-quad.sh "$MG5" "$root/tests/results/static-quad"
col="$root/tests/results/static-quad/COLLIER-1.2.9"
work=$(mktemp -d "$root/tests/results/static-vertex.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/static-madloop/probe.py" "$MG5" "$UFO" "$col"
~~~

Pass `--reuse` to rerun linked probes or `--replay` to recover the
tables from the 60 logs named `static-*.raw`. The local raw archive
is `tests/results/static-magnetic-mg/static-madloop-raw.zip`. Other
logs in it are exploratory scans. The archive is a disposable local
cache and is unnecessary for fresh generation.
