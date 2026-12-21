# Charged weak scattering into fermions in MadLoop

[The driver](fermions.py) generates the full virtual correction for
$W^\pm A,W^\pm Z,W^\pm h$ into each of the six corresponding charged
pairs and $W^+W^-$ into each of the twelve neutral pairs. We use the
[model 1](../../../models/vars1.mdl) masses and Yukawa couplings, zero
widths, diagonal mixing, the Thomson charge, $g_s=1.117$ and $\mu=M_Z$.
The first beam travels along positive z. The first outgoing particle
has positive x momentum. For $W^+$ it is a neutrino or up-type quark,
and for $W^-$ the corresponding antiparticle. For the two-W initial
state the outgoing fermion comes first. Our points
$(\sqrt{s},\cos\theta)$ in GeV are $(300,0.3),(500,-0.4),(800,0.27)$,
replacing 300 by 400 only for a top pair. These are fixed-point
virtual results with no phase space factors or real emission.

MG5_aMC 3.8.1 generates one process per weak representation with the
[private massive UFO](../charged-decay-madloop/decays.py). We permute
complete doublets and all corresponding Yukawas to scan each
generation. No HEPCAT amplitude enters the calculation. The
[quadruple probe](../neutrino-boson-madloop/virtual.py) reads the
complex interference before its imaginary part is discarded. CutTools
uses the restored external shells. Rational contributions are included
and massive subtractions are added separately. The [EW](ew-subtractions.csv)
and [QCD](qcd-subtractions.csv) files retain both contributions.

The [2,997 EW](ew-helicity.csv) and [1,944 QCD](qcd-helicity.csv)
spin rows contain
the color sum of $|B|^2$ and both parts of $2B^*V$ for the single
infrared pole and finite term. The [144 EW](ew-averaged.csv) and
[72 QCD](qcd-averaged.csv) averages sum final spins and divide by the
number of initial spin choices. All spin labels are twice-helicities.
The [EW](ew-checks.csv) and [QCD](qcd-checks.csv) checks use the
averaged Born square to normalize deviations of fixed-spin tree,
single-pole and forbidden-neutrino projections. The double pole must
vanish.

## Local terms and poles

[The tree and local terms](variation.py) use two-component spinors,
keeping both chiral weights for massive fermions. For the two orders
of the insertions on each open line, differentiate the couplings,
the internal mass and the denominator. Each external spinor gets
half the field residue of the corresponding chirality. The
$W^+W^-$ initial state has one allowed fermion exchange. We add
neutral vector and Higgs exchanges with their respective mass and
coupling shifts. For an initial charged pair we include charged
vector and charged scalar exchanges separately with the tadpole
in the scalar denominator. At a $W,V$ endpoint the scalar to
longitudinal prescription follows [the vector pair
calculation](../charged-boson-madloop/).

The [top phase table](top.csv) separates real pole schemes and the
absorptive diagnostic. An external left-handed top gets half the
left residue transfer of [the neutral calculation](../neutral-charged-madloop/).
The charged scalar coupling proportional to $m_t$ selects the other
chirality from the charged current. It requires the additional
imaginary fractional shift
$i\operatorname{Im}[\delta m_t/m_t+(\delta Z_R-\delta Z_L)/2]$.
The complex diagnostic restores the imaginary mass and field shifts
instead. These changes leave the real interference and poles fixed.

For a check on the infrared pole of $2B^*V$, take incoming signs on
charges $Q_i$ and momenta $p_i$. Define
$\cosh\chi_{ij}=|p_i\cdot p_j|/(m_i m_j)$ for charged pairs. The
electromagnetic pole coefficient divided by $|B|^2$ is

$$
 -\frac{e^2}{4\pi^2}\sum_{i<j}Q_iQ_j
 [(\chi_{ij}-i\pi\Theta(p_i\cdot p_j))\coth\chi_{ij}-1].
$$

For the gluon pole use only the outgoing quark pair with opposite
unit charges and replace $e^2$ by $4g_s^2/3$.

## Real-rate check

[The full comparison](longitudinal.csv) saves the Born square, all pole
coefficients and the full finite interference at each spin twice.
The raw columns use real pole counterterms in the linear gauge, with
no absorptive transfer. They include the ordinary real subtractions.
The subtraction tables separately retain the MadLoop terms before
those subtractions. The remaining columns use the longitudinal
prescription after the absorptive transfer.
[The replay test](../charged-boson-madloop/spincheck.py) requires
exact equality of the Born, pole and real finite columns for every
spin. [The summary](longitudinal-checks.csv) gives maximum absolute
changes at each point. The spin-summed real virtual rates therefore
do not depend on this imaginary-part prescription.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/charged-current-boson.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/charged-current-boson-madloop/fermions.py" "$MG5" "$UFO"
~~~

Append `--reuse` to rebuild existing exports or `--replay` to read
the saved records. The local archive is
`tests/results/charged-current-boson-mg/charged-current-boson-madloop-raw.zip`.
A new calculation does not require any cache.
