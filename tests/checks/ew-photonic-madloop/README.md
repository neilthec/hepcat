# Photonic virtual corrections with massive incoming and outgoing fermions

These independent MadLoop calculations test the signed interference in
$e^-e^+\to t\bar t$. They isolate photon corrections to charged external
lines, including the boxes connecting the two pairs. They exclude vacuum
polarization, purely weak loops, real radiation and top decays. In particular,
they do not represent the full electroweak correction or a cross section.

## What MadLoop computes

`photonic.py` builds two private validation models from MG5_aMC 3.8.1's
`loop_sm`. It reads physical parameters from `models/vars1.mdl` via
[the massive-beam input helper](../ew-charged-pair-madloop/physical.py).
It reads no HEPCAT expressions, form factors, integrals or numerical results.

* `virtual` keeps only photon exchange. Each charged pair receives a
  vertex correction. The direct and crossed two-photon boxes contribute.
  MadLoop reports 1 Born, 4 loop, 2 rational and 8 UV contributions.
* `neutral` includes the photon, the chiral $Z$, its neutral Goldstone
  boson in Feynman gauge and the Higgs. Both photon attachments to the
  other neutral exchanges enter the boxes. The full Born amplitude
  interferes with the full photonic correction. MadLoop reports 4 Born,
  22 loop, 8 rational and 40 UV contributions.

The driver copies MadGraph's tree couplings and Lorentz structures. The
external top color is a spectator, so we compute one color and multiply
the result by three. The generated names `eminus` and `eplus` keep signs
out of the Fortran external wave counterterm names. The `virt=QED` loop
filter keeps loops with more than two propagators and at least one photon.
For photon exchange alone the last condition is automatic.

The private UFO takes the Abelian part of the mixed counterterms in
`loop_sm/CT_parameters.py` and `CT_couplings.py` by replacing $g_s^2 C_F$
with $e^2 Q_f^2$. With $U_f=e^2 Q_f^2/(16\pi^2)$ the on-shell external
wave contribution per charged leg and Yukawa correction are

$$
 \frac12\delta Z_f=-\frac{U_f}{2}
 \left(\frac{3}{\epsilon}+4-3\log\frac{m_f^2}{\mu^2}\right),
 \qquad \frac{\delta y_f}{y_f}=\delta Z_f .
$$

Here the UV and IR poles use a common $\epsilon$. The model uses
`UV_yuk_t` for the mass prescription. In the 't Hooft-Veltman convention
the local rational vertex multiplies the corresponding tree coupling
by $-2U_f$ for a vector and $-4U_f$ for a scalar or pseudoscalar, as in
`R2MixedFactor`, `R2_ttH` and `GC_R2_1095`. There is no charge shift
from vacuum polarization in this subset.

The inputs use $m_e=0.0005$, $m_t=172.5$, $M_W=80.385$ GeV,
$\sin\theta_W=0.474$, $e=0.31333$ and
$\mu=M_Z=M_W/\cos\theta_W$. The driver obtains $G_F$ from these inputs,
sets the Yukawa masses equal to the corresponding pole masses and sets
all widths to zero. The two auxiliary scans replace the beam mass and
Yukawa mass by $0.105$ and $1.777$ GeV with all other inputs unchanged.

## Reading the tables

Each sample covers $\sqrt{s}=400,500,750$ GeV and the seven cosines
$-0.79,-0.64,-0.30,0,0.30,0.64,0.79$ between the electron and top.
`energy` and `mu` are measured in GeV. `born` gives the spin-averaged
tree square. `double_pole`, `single_pole` and `finite` give the dimensionless
Laurent coefficients of $2\,\mathrm{Re}(B^*V)$ with MadLoop's common
pole factor removed. All include the couplings, the initial average
$1/4$ and the final spin and color sums. No flux or phase space enters.

| Files | Treatment |
| --- | --- |
| `virtual.csv`, `neutral.csv` | Ordinary axis-aligned momenta |
| `virtual_shell.csv`, `neutral_shell.csv` | Rotated momenta preserving the incident mass shell more accurately |
| `virtual_invariants.csv`, `neutral_invariants.csv` | Axis-aligned momenta with known external scalar invariants preserved |
| `virtual_precision.csv`, `neutral_precision.csv` | Same invariant treatment and full precision in the real logarithm argument |
| `mass_scan.csv` | Both auxiliary masses and both models, with rotated `finite` and ordinary `axis_finite` |
| `mass_scan_invariants.csv`, `mass_scan_precision.csv` | The two precision settings for the auxiliary masses |

Use the `*_precision.csv` tables for the closest comparison. The remaining
tables preserve the diagnostic results. The mass scans use `exchange=photo`
for the vector model and `exchange=neutral` for the second model.

## Why several precision settings matter

The standalone probe uses CutTools with quadruple-precision integrands,
mode 4 and all helicities. After a discarded initialization call it sets
the OneLOop on-shell threshold to $10^{-9}$ GeV$^2$. The CutTools default
$10^{-6}$ GeV$^2$ exceeds the electron squared mass. The driver checks
MadLoop status 120, a vanishing double pole and the signed massive-pair
single pole, including its part odd in the scattering angle.

1. At high beam energy a double-precision momentum can lose accuracy in
   $E^2-|\mathbf p|^2$. `virtual.f` repeats each point with a small
   transverse beam momentum computed in quadruple precision. The change
   in the finite term divided by the Born square reaches $1.08\times10^{-5}$
   for the electron in the photon model. At the two larger masses it
   falls to $1.35\times10^{-10}$ and $9.42\times10^{-13}$.
2. Rotation alone does not protect the mass shell of momentum differences
   passed to scalar integrals. A separate executable links a private copy
   of CutTools' `cts_loopfunctions.f90`. In the multiprecision two-, three-
   and four-point wrappers it replaces a computed squared momentum by
   the known external squared mass when the two differ by less than
   $10^{-9}$ GeV$^2$. At these points $s,t,u$ and zero are all outside
   those windows. The scalar integral routines and reduction coefficients
   are unchanged. The driver repeats this check with rotated beams,
   reversed propagator order (mode 5) and a $10^{-8}$ GeV$^2$ threshold.
3. The generated `MP_REGLOG` in `Source/MODEL/model_functions.f` sets
   `ARG=CMPLX(REAL(ARG,KIND=16),0.0E0_16)` for a real argument.
   Without an explicit result kind, GNU Fortran rounds this value to
   default real before assigning it to the higher-precision variable.
   A third executable links a private copy with `,KIND=16` added to this
   constructor. This affects the wave and Yukawa logarithms. No
   counterterm formula changes.

For photon exchange, writing $x_f=m_f^2/\mu^2$, the expected change
from narrowing the two wave logarithms, divided by the Born square, is

$$
 \frac{V_{\rm invariants}-V_{\rm precision}}{B}
 =6\sum_{f=e,t} U_f \log\left(\frac{\mathrm{float32}(x_f)}{x_f}\right),
$$

where $B$ denotes the tree square and $V$ the finite interference here.
The three predicted shifts are $1.49534\times10^{-10}$,
$1.24998\times10^{-10}$ and $9.96604\times10^{-11}$. The independently
linked executables reproduce them to within $2.1\times10^{-16}$ of the
Born square in this run. This expression is a check only. No numerical
offset is added to a table. The installation and native executables
remain unchanged.

## Regeneration

Start at the HEPCAT root. Use a standalone MG5_aMC 3.8.1 installation
with its bundled `loop_sm`, CutTools and OneLOop, Python 3.9 or newer,
NumPy, GNU Fortran with `REAL*16`, a C++ compiler and Make. Use absolute
paths without spaces. The script builds in a fresh directory and writes
its CSV files there.

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
mkdir -p tests/results
work=$(mktemp -d "$root/tests/results/ew-photonic.XXXXXX")
cd "$work"
python3 "$root/tests/checks/ew-photonic-madloop/photonic.py" "$MG5"
```

Use `--reuse` in the same directory to repeat just the standalone builds
and probes after an export. Compare the generated CSV files with those
here before removing the temporary directory.
