# The independent gluon dijet check

This test generates `g g > g g QCD=2 QED=0 [QCD]` in a private
MG5_aMC 3.8.1 copy with all six quark masses. The calculation is the
gluon partonic coefficient at fixed 500 GeV, without parton densities.
It excludes final massive quark pairs. The initial gluons are factorized
in the six-flavor scheme at the model Z mass. Since all quark masses
are nonzero, only gluons appear in the unresolved splitting functions.

MadGraph generates the four Born diagrams, the 25 real-emission diagrams
and the 186 loop diagrams for the reference. MadFKS performs its own
subtraction and fixed-order MINT integration. The [beam map](gluon_beams.py)
uses the nonprojected initial-state recoil at fixed energy so that
the two collinear remnants and the real emission are integrated over
the partonic range. The two final gluons are identical. The three
sectors therefore use sisters 1, 2 and 4. The sum includes the native
final symmetry factors. We call the native FastJet interface on the
positive-energy final momenta. At least two anti-kt jets with
$R=0.4$ must exceed 150 GeV in transverse momentum.

## Virtual convention

The [standalone calculation](../../checks/gluon-elastic-madloop/README.md)
fixes the independent massive ultraviolet and rational terms. Define
$x=\cos^2\theta$, $a_s=g_s^2/(16\pi^2)$ and use the incident spin
and color average before the identical-particle divisor. Then
$$
 B=\frac{9g_s^4(3+x)^3}{8(1-x)^2},\qquad
 \frac{C_{-1}}{B}=-30a_s,
$$
$$
 \frac{C_0}{B}=-\frac{8a_s}{3}\sum_{q=1}^6\log\frac{\mu^2}{m_q^2}
 +\frac{2a_s(m_u^2+m_d^2+m_c^2+m_s^2)}{s}
 \frac{123+302x+52x^2+34x^3+x^4}{(1-x)(3+x)^3}.
$$

The first term sums the external field variations. The coupling
subtraction is a pure pole. For the last term sum the mass contribution
of the four missing light slots in the private UFO. Contract each
exchange in the [two independent color tensors](../../checks/gluon-elastic-madloop/four_gluons.py)
with the full Born amplitude using the color metric with diagonal 72
and off-diagonal 36. The factor for an exchanged invariant $k^2$ is
$-2a_s\sum_{u,d,c,s}m_q^2/k^2$. Adding all three exchanges, doubling the
interference and summing transverse spins gives the rational function above.
The compiled [local insertion](elastic_ct.py) supplies $B/2$ and $C/2$
to match the native normalization. The running coupling contributes
four powers to $B$ and six to $C$. These are validation inputs only.

## Reproduction

Use the setup in [the native guide](README.md), with MG and UFO the
two external directories. WORK should be a fresh scratch directory
outside MG. HOST should point to an actual public HEPCAT gluon export
after both integrations, containing `rates.tsv`, `components.tsv`,
`radiation.json` and `inputs.json`.

~~~sh
d=tests/SM-1-loop-inventory/native-neutral
python3 -B "$d/elastic-check.py"
python3 -B "$d/elastic_run.py" --mg "$MG" --ufo "$UFO" --work "$WORK"
python3 -B "$d/elastic-point.py" --qp "$WORK/refGG"
python3 -B "$d/elastic-report.py" "$WORK" --hosts "$HOST" --output "$WORK/audit"
~~~

The local test compares 45 points against the spin and color variations
at three energies, five directions and three scales. The point test
uses the compiled native MadLoop matrix, including its actual local
insertion, and compares the Born, double pole, single pole and finite
interference at the three independent standalone points. The final
audit checks both incident collinear sectors and the final sector,
retains the number of individual misses in the native limit tests,
and checks all 20 poles. It reconstructs each signed host integral
from positive and negative surveys, counting the common real sampling
error once per host. The difference against MadFKS includes both
integration errors. The two host comparisons share samples and are
correlated. A negative fixed-order coefficient at this restrictive
threshold is possible. The comparison is a test of the specified
coefficient and does not quantify missing higher-order corrections.

For the alternative asymmetric 100 and 60 GeV selection at $R=0.6$,
use `--asymmetric` on the driver and the report and supply a matching
host calculation. A test of the symmetric choice alone gives no
validation for this other cut.
