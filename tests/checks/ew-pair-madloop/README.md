# Electroweak production of massive fermion pairs

These comparisons use unmodified MG5_aMC 3.8.1 matrix elements. MadLoop
supplies the virtual interference and MadGraph the radiative tree square.
Neither calculation reads any HEPCAT expression or numerical result.

| Key | Process | Bottom mass (GeV) |
| --- | --- | ---: |
| nt | $\nu_e\bar\nu_e\to t\bar t$ | 0 |
| et | $e^- e^+\to t\bar t$ | 0 |
| nb | $\nu_e\bar\nu_e\to b\bar b$ | 4.7 |

## Inputs and charge convention

The top pole mass and its Yukawa mass are both 173 GeV. The bottom
Yukawa mass equals its pole mass. All other fermions are massless.
We take $M_Z=91.188$, $M_W=80.419$ and $M_h=125$ in GeV, diagonal
quark mixing, $\alpha^{-1}(M_Z)=132.507$ and
$\sin^2\theta_W=1-M_W^2/M_Z^2$. We set all widths to zero and use
real on-shell mass and field counterterms. In particular the UFO's
top field counterterms take the real parts of the functions selected
by the real-mass prescription. The test uses the top as an external
particle. It does not describe its decay.

The [same charge convention as the massive decay tests](../massive-ew-madloop/README.md)
includes the bottom quark in the light-flavor subtraction at $M_Z$,
even for the massive bottom. The top contribution stays at zero momentum.
For nb use `charge_at_mz={"b"}`. Relative to subtracting the massive
bottom at zero momentum, the finite change is

$$
 \Delta(\delta e/e) =
 \frac{\alpha N_c Q_b^2}{6\pi}
 \left[\frac53+4r-(1+2r)\beta_b\log\frac{1+\beta_b}{1-\beta_b}\right]
 =-0.000566900971919,\qquad
 r=\frac{m_b^2}{M_Z^2},\quad\beta_b=\sqrt{1-4r}.
$$

There are two powers of the electric charge in the Born amplitude.
The interference divided by the Born square therefore changes by
$4\Delta(\delta e/e)=-0.00226760388767$. The CSVs already use the
UFO convention. No shift has been applied to them.

## Virtual matrix elements

The three processes use `[virt=QED]` with zero QCD order in Feynman
gauge. The reduction library is CutTools. The program leaves the UV
and IR switches distinct when restricting the model and sets both to
one at evaluation. The beam along the positive third axis is the
incoming fermion. The polar angle is measured from that beam to the
final fermion. We use all nine combinations of $\sqrt{s}=400,500,750$
GeV and $\cos\theta=-0.64,0.30,0.79$ with $\mu=M_Z$, plus the
central configuration with $\mu=2M_Z$.

* `virtual.csv` has 30 native spin averages. Both neutrino and electron
  beams include the average over four incident spin label combinations.
  Multiply the neutrino rows by four for physical beams.
* `helicity.csv` has all 480 fixed-helicity rows, including 160 nonzero
  Born squares. Labels are twice the helicities in physical order
  with incoming particles first. Sum over all 16 rows and divide by
  four to recover each native average.

The last four columns give the Born square and the double pole,
single pole and finite coefficient of $2\,\mathrm{Re}(B^*V)$ with
the common MadLoop pole factor removed. They include final color
sums and couplings. No flux or phase space is included. These checks
do not determine the entire complex amplitude.

The driver verifies the Born terms at each helicity, the summed
results, the model and coupling orders, MadLoop status codes and
the universal pole coefficients. In units of $|B|^2\alpha/(2\pi)$
the poles are

$$
 V_{-2}=-2Q_i^2,\quad
 V_{-1}=2Q_f^2\left[\frac{1+\beta^2}{2\beta}
 \log\frac{1+\beta}{1-\beta}-1\right]
 -Q_i^2\left[3+2\log\frac{\mu^2}{s}\right]
 -4Q_iQ_f\log\frac{1+\beta\cos\theta}{1-\beta\cos\theta},
 \qquad \beta=\sqrt{1-4m_f^2/s}.
$$

Here $Q_i,Q_f$ are the charges of the incoming and outgoing fermions.
At the central point the driver repeats the comparison with a rotated
azimuth and CutTools mode 1. The tables use mode 4. It also checks
the finite shift $L V_{-1}+L^2V_{-2}/2$ for $L=\log 4$ under a
doubling of the scale.

## Angular integrals

`rates.csv` contains independent MadLoop quadrature for the two
neutrino channels at 500 GeV. Each column $X$ is integrated as

$$
 \frac{4\beta}{32\pi s}\int_{-1}^1 X_{\rm native}(z)\,dz,\qquad
 z=\cos\theta.
$$

This includes the physical neutrino normalization. The units are
$\mathrm{GeV}^{-2}$. The finite term is virtual only. Gauss-Legendre
nodes in $z$ are evaluated directly by MadLoop. Orders 16 and 32
allow comparisons at identical nodes. The higher orders are 64 for
nt and 256 for nb. The change in the finite term from 32 nodes to
the higher order was $7.9\times10^{-11}$ relative for the top and
$3.6\times10^{-6}$ for the bottom. An additional check at 128 and
384 nodes respectively changed the higher-order results by less
than $1.3\times10^{-12}$ relative.

## Radiation

`real.csv` gives 36 points for $\nu_e\bar\nu_e\to t\bar t\gamma$.
The photon energy is the fraction $r$ of $(s-4m_t^2)/(2\sqrt{s})$.
The photon travels along the third axis. In the pair rest frame the
top lies in the first and third coordinate plane with positive first
component and polar cosine $c$ relative to the photon. The two
invariants $x=2p_t\cdot k$, $y=2p_{\bar t}\cdot k$ are in
$\mathrm{GeV}^2$.

The six columns from `px` to `nz` are the radiative squares for
incident neutrino directions $+x,-x,+y,-y,+z,-z$. All six include
the factor of four restoring physical neutrino beams. The last column
is their mean. Since the beam couples through one neutral spin-one
current, its angular dependence is at most quadratic. These six
directions integrate the first and second angular moments exactly.
The squares include all final colors and spins, with units
$\mathrm{GeV}^{-2}$. They are point tests before integration of the
photon energy and pair angles.

## Reproduce the four tables

Use [the official EW UFO and dependencies](../sm-loop-madloop/README.md),
NumPy and absolute installation paths without spaces. From the HEPCAT
root start in an empty scratch directory.

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results
cd "$(mktemp -d "$root/tests/results/pair-ref.XXXXXX")"
python3 -B "$root/tests/checks/ew-pair-madloop/pair.py" "$MG5" "$UFO"
```

Add `--reuse` to repeat the checks in a previously generated directory.
The script uses the [four-fermion driver](../ew-four-madloop/four.py)
with the massive momenta in `four.f`. Generated projects, build logs and
raw MadLoop output stay in the scratch directory.
