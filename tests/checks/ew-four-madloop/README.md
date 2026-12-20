# Independent electroweak four-fermion reference

MG5_aMC 3.8.1 generated the standalone `[virt=QED]` processes below in
Feynman gauge with the `loop_qcd_qed_sm` model and zero QCD coupling
order. The driver uses CutTools and MadLoop's own Born, virtual and
counterterm matrix elements. It reads no HEPCAT amplitudes.

## Channels

Each group supplies two CSVs. Their names end in `virtual.csv` for
native spin averages and `helicity.csv` for fixed spins. A channel key
is unique within its group. The angles and helicities follow the
physical initial and final particle order in the table.

| Group | CSV prefix | Incident pair | Channel keys and final pairs |
| --- | --- | --- | --- |
| `four` | none | `ve ve~` | `nm` → `vm vm~`, `m` → `mu- mu+`, `d` → `d d~`, `u` → `u u~` |
| `four` | none | `ve vm` | `cross` → `ve vm` |
| `extra` | `extra-` | `ve ve~` | `b` → `b b~`, `ne` → `ve ve~`, `e` → `e- e+` |
| `charged` | `charged-` | `e- e+` | `m` → `mu- mu+`, `u` → `u u~`, `d` → `d d~`, `b` → `b b~`, `e` → `e- e+`, `ne` → `ve ve~`, `nm` → `vm vm~` |
| `current` | `current-` | `ve e+` | `m` → `vm mu+`, `u` → `u d~` |

All external particles are massless. The top has mass 173 GeV and its
Yukawa input is also 173 GeV. The quark mixing matrix is the identity.
The pole masses in GeV are $M_Z=91.188$, $M_W=80.419$ and $M_h=125$.
All widths vanish. We take $1/\alpha(M_Z)=132.507$, the on-shell weak
angle and both pole switches equal to one at evaluation.

The `energy` column gives $\sqrt{s}$ in GeV. The first incoming particle
travels in the positive third direction. The first outgoing particle
lies in the plane at azimuth zero and polar cosine `costheta` relative
to that direction. Thus $t=-s(1-\cos\theta)/2$, $u=-s(1+\cos\theta)/2$.
Each process has the nine combinations of 130, 200 and 300 GeV with
cosines $-0.64,0.3,0.79$ at $\mu=M_Z$. One further point repeats the
200 GeV, 0.3 point at $\mu=2M_Z$.

## Reading the numbers

The last four columns give the Born square and the double pole, single
pole and finite coefficient of $2\,\mathrm{Re}(B^*V)$ including the
couplings. They are dimensionless. All final colors are summed. There
is no real emission, phase space, flux, or division by the Born term.
The virtual interference does not determine every complex helicity
amplitude.

**MadLoop averages over four incoming spin combinations even for
neutrino beams in these standalone exports.** The generated files
give `IDEN=4` and `HELAVGFACTOR=4`. For physical beams,
multiply the native spin average by four for two incident neutrinos
or antineutrinos and by two for a neutrino and unpolarized positron.
Leave the electron-positron average unchanged for unpolarized beams.

In the fixed-spin tables `h1` through `h4` are twice the physical
helicities in the order above, including the incident particles.
These values have no initial spin average. Sum all 16 rows and
divide by four to obtain each native average. The 170 kinematic
inputs have 2,720 helicity rows, 410 with nonzero tree amplitudes.
The tables retain the forbidden combinations and raw pole residuals.

For example, at 200 GeV, cosine 0.3 and $\mu=M_Z$ the `four` channel
`nm` gives a native Born value 0.01266818404436 and finite coefficient
$-0.000340434638687$. The only nonvanishing helicities
$(-1,+1,-1,+1)$ give 0.05067273617745 and $-0.00136173855475$.

## Checks run by the driver

The driver checks the expected electroweak content of every process,
the inputs, the MadLoop status, the Born normalization for every
helicity and the sum of the helicity results. It uses the all-outgoing charges $Q_i$ to check the poles.
Here $a=|B|^2\alpha/(2\pi)$ and $s_{ij}$ is the invariant mass squared
of the all-outgoing pair.

$
 V_{-2}=-a\sum_i Q_i^2,\qquad
 V_{-1}=a\left[-\frac32\sum_i Q_i^2+
 2\sum_{i<j}Q_i Q_j\log\frac{\mu^2}{|s_{ij}|}\right].
$

For example, the charged current with an outgoing up quark has charges
$(0,-1,2/3,1/3)$. The angle enters the single pole through the $u$
and $t$ invariants of pairs (2,3) and (2,4).

At the central point it also checks the finite change
$L V_{-1}+L^2 V_{-2}/2$ with $L=\log 4$ under doubling the scale,
an azimuthal rotation of 0.79 radians and a separate run with
CutTools mode 1. The saved results use mode 4. These checks diagnose
the reference run itself. The HEPCAT comparison is separate.

## Reproduce the tables

Use the [same dependencies and UFO archive](../sm-loop-madloop/README.md)
as the other electroweak tests. Phase-space probes need the standalone
generator, Python, GNU Fortran and Make. Start in the HEPCAT root and
supply absolute paths without spaces.

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results
cd "$(mktemp -d tests/results/ew-four.XXXXXX)"
python3 "$root/tests/checks/ew-four-madloop/four.py" "$MG5" "$UFO"
```

Generation starts in an empty directory. The script runs a private copy
of MadGraph using one build worker and leaves the CSVs, generated
projects, cards, build logs and raw probe output in that directory.
Select a subset with `--groups` followed by one or more of
`four`, `extra`, `charged` and `current`. Add `--reuse` to replay an existing
export in the same directory.
