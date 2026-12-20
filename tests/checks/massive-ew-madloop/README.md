# Electroweak decays with massive quarks

These are independent MG5_aMC 3.8.1 reference values. MadLoop supplies the
renormalized virtual interference and MadGraph supplies the tree squares
with an additional photon. The generator reads no HEPCAT amplitudes.
The CSV files give matrix elements at fixed kinematics, before phase space
or the decay flux factor.

| Channel | Parent | First daughter | Second daughter | Parent states averaged |
| --- | --- | --- | --- | --- |
| Zb | $Z$ | $b$ | $\bar b$ | 3 spins |
| hb | $h$ | $b$ | $\bar b$ | 1 |
| tbW | $t$ | $b$ | $W^+$ | 2 spins and 3 colors |
| Wtb | $W^+$ | $t$ | $\bar b$ | 3 spins |
| Wtau | $W^+$ | $\nu_\tau$ | $\tau^+$ | 3 spins |

* **virtual.csv** has six parameter points each for Zb, hb and tbW.
  **Wtb.csv** adds six tests of the crossed charged current. They use
  artificial top masses of 25 and 35 GeV to open this decay. Wtb is a
  kinematic check only.
* **helicity.csv** contains all 108 outgoing helicity pairs across the
  24 parameter points, including the tiny residuals in forbidden channels.
  The one-based MadLoop leg labels h2 and h3 refer to the first and
  second daughters respectively. For a fermion or antifermion these
  numbers are twice the physical outgoing helicity. For the $W^+$ they
  are $-1,0,+1$ along the W momentum. Thus tbW with h2 = -1 and h3 = 0
  selects a negative-helicity bottom and a longitudinal W. The parent
  is at rest. The parent spin is averaged, all final colors are summed
  and the initial top color is averaged. Sum the rows with identical
  input parameters directly to recover the unpolarized result.
* **real.csv** gives twelve photon phase-space points for each quark
  channel. **Wtau.csv** gives twelve more for the leptonic channel with
  $m_\tau=1.777$ GeV and a massless neutrino. These files label the three
  *daughters* 1, 2 and 3 in table order with the photon last. Thus
  $s_{13}=2p_1\cdot k$ and $s_{23}=2p_2\cdot k$ use positive outgoing
  momenta. The last column is the full radiative tree square summed over
  daughter spins and colors. The photon energies are 0.0001, 0.19, 0.45
  and 0.89 of the kinematic maximum. The cosines between the first daughter
  and the photon in the nonradiative pair rest frame are -0.95, 0.35
  and 0.985.

To read the central fixed-helicity tbW comparison from the repository root,
select the channel and its mass and scale inputs before summing.

```python
import csv
from pathlib import Path

reference = Path("tests/checks/massive-ew-madloop")
with (reference / "helicity.csv").open() as stream:
    rows = [r for r in csv.DictReader(stream) if r["channel"] == "tbW"
            and tuple(float(r[k]) for k in ("mw", "mh", "mt", "mb", "mu"))
            == (80.419, 125., 173., 4.7, 91.188)]
assert len(rows) == 6
for r in rows:
    print(r["h2"], r["h3"], r["born"], r["finite"])
print(sum(float(r["finite"]) for r in rows))  # approximately -122.28189949
```

## Normalization and checks

The virtual files give the Born square and the double pole, single pole
and finite coefficient of $2\operatorname{Re}(B^*V)$ as returned by
MadLoop, including all couplings. The command `[virt=QED]` includes weak
and virtual photonic corrections. All widths vanish. The $t$ and $b$
Yukawa inputs track their masses and the other fermions are massless
in the virtual tests. The independent tau test is restricted to real
emission because the UFO uses massless tau wave-function counterterms.

The inputs have masses and $\mu_R$ in GeV, $\alpha^{-1}=132.507$ and
$\sin^2\theta_W=1-M_W^2/M_Z^2$. The five variations change $M_W$, $M_h$,
$m_t$, $m_b$ and $\mu_R$ one at a time. Both pole switches equal one at
evaluation. The charge uses the model's $\alpha(M_Z)$ prescription,
including the massive bottom in the light-flavor subtraction. Relative
to keeping the bottom contribution at zero momentum, the finite change
in $\delta e/e$ is

$$
\frac{\alpha N_c Q_b^2}{6\pi}
\left[\frac53+4r-(1+2r)\beta\log\frac{1+\beta}{1-\beta}\right],
\qquad r=\frac{m_b^2}{M_Z^2},\qquad \beta=\sqrt{1-4r}.
$$

This shift multiplies twice the Born square in the interference. The
probe checks the model charge counterterm directly, with no shift applied
to the stored numbers.

The driver checks each total against the analytic Born square, the
massive soft pole and a vanishing double pole. It also checks the
finite shift under $\mu_R\to 2\mu_R$ against $\log(4)$ times the single
pole. For each virtual point it calls the summed and fixed-helicity
routines, checks their agreement and repeats the calculation after a
rotation and with a second CutTools mode. The fixtures use mode 4 with
a double precision integrand and the first daughter's polar cosine 0.6.

## Regeneration

Use the [SM loop prerequisites and UFO archive](../sm-loop-madloop/README.md).
Run in an empty scratch directory with absolute input paths. The script
creates a private MadGraph copy with one worker. It changes the parameter
restriction cards in that copy only. The generated exports, raw probe
outputs, logs and five CSV files remain in the scratch directory.

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results/massref
cd "$(mktemp -d tests/results/massref/run.XXXXXX)"
python3 "$root/tests/checks/massive-ew-madloop/massive.py" "$MG5" "$UFO"
```

Repeat the last command there with `--reuse` to keep the three existing
standalone exports.
