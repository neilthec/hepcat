# Elastic neutrino scattering

These are pointwise validation programs. No part of HEPCAT's construction
or its numerical export reads these sources or the generated tables.
The physical order is $\nu f\to\nu f$ or $\bar\nu f\to\bar\nu f$. The first beam travels
along the positive third axis and $\cos\theta$ is the angle cosine of
the scattered first particle. Keep all nine charged fermion masses and
use the first procedure for a charged fermion outside the neutrino's
doublet. The second procedure includes the charged partner.

## Different doublets

Use the [independent reference setup](../inverse.md#independent-phase-space-points)
for the two extended-precision COLLIER libraries, the massive UFO and
MadGraph. Use absolute paths for the installations. Run the following
from the HEPCAT root, with a new scratch directory.

~~~sh
d="$PWD/tests/SM-1-loop-inventory/scattering/nu-transfer"
out="$PWD/tests/results/neutrino-transfer"
mkdir -p "$out/ml"
python3 -B "$d/signed.py" "$LIBS" "$out/reference.csv"
(cd "$out/ml" && python3 -B "$d/madloop.py" "$MG5" "$UFO")
python3 -B "$d/merge.py" "$out/ml" "$out" --signed "$out/reference.csv"
tests/results/sm-ir/test_sm_neutral_transfer models "$out"
~~~

* The signed Feynman check evaluates both incident neutrino charges
  with either sign of the charged species. For an antineutrino the
  incoming spinor is the row, the outgoing spinor is the column,
  the momenta on this line are $-p_3,-p_1$, and $h_1=h_3=+1$.
  Each amplitude is evaluated directly. The check keeps its complex
  phase, tests the two loop momentum routings, changes
  the current basis, checks UV cancellation and the massive soft pole,
  and repeats at twice the scale. The spacelike transfer is
  $t=-2k^2(1-\cos\theta)$ with $k=(s-m_f^2)/(2\sqrt{s})$.
* The MadLoop check generates both neutrino and antineutrino processes.
  The parameter card permutes whole families, with all masses and
  Yukawa couplings moved together. Independent on-shell shifts replace
  the UFO's light-mass UV prescription. A second run with a changed
  phase projects the imaginary interference. Electroweak and strong
  insertions on an external quark are combined with one Born term.
* The incoming neutrino has a single physical helicity. The spin
  average therefore divides the sum by two. The quark colors cancel
  between the final sum and the initial average. The comparison checks
  this normalization, all four charged-spin combinations, and charge
  conjugation with reversed helicities at fixed kinematics.
* There are 96 reactions, each at 500 GeV and cosine 0.4 and 800 GeV
  and cosine $-0.27$, with scales $M_Z$ and $2M_Z$ at each point.
  The outputs include 1,536 signed amplitudes, 1,536 fixed-helicity
  MadLoop interferences and 384 spin averages.

To replay without regenerating, use the same work directory and add
`--generated` to rebuild the probes, `--reuse` to rerun the compiled
binaries or `--replay` to reread complete logs. The twenty MadLoop
projects can also run separately with `--index` from 0 through 19.
Use distinct work directories for concurrent builds and place each
`transferN.csv` directly under `ml/` or in `ml/work-N/`. The native
[MadFKS integrations](../nu-fks/) require separate real radiation and
subtraction calculations.

## The charged partner

The four additional MadLoop projects with indices 20 through 23 give
twelve reactions. For each reaction the weak current is charged after
exchanging the two fermion rows. The exchanged invariant is $s$ for an
incident neutrino and antilepton, and $u$ for an incident neutrino and
charged lepton. Reverse these assignments for an antineutrino.
Keep the exchange sign while adding the two amplitudes
before forming the interference. In the massive UFO check the charged
vector and scalar Born components require distinct local shifts. Both
are projected against the entire Born amplitude.

~~~sh
p="$out/partners"
mkdir -p "$p/ml"
python3 -B "$d/signed.py" "$LIBS" "$p/reference.csv" --partners
(cd "$p/ml" && python3 -B "$d/madloop.py" "$MG5" "$UFO" --partners)
python3 -B "$d/merge.py" "$p/ml" "$p" --signed "$p/reference.csv" --partners
tests/results/sm-ir/test_sm_neutral_transfer models "$p"
~~~

The extra tables contain 192 signed amplitudes, 192 fixed-helicity
interferences and 48 averages. To request a fresh virtual grid and
real-emission comparison during integration, see the
[host instructions](../../../../Documentation/Source/SM-loop-hosts.md#elastic-neutrino-scattering).
