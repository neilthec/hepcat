# Integrated weak interference for two charged pairs

These tests integrate $e^-e^+\to t\bar t,b\bar b,\mu^-\mu^+$ over the
full polar angle using independent MadLoop matrix elements. For each
process we use the mass and Yukawa coupling of model 1, vanishing
widths, diagonal quark mixing, the Thomson charge and $\mu=M_Z$.
No HEPCAT matrix element or integral enters the reference.

## What is included

Use the row with the highest order for each final fermion and energy in
`rates.csv`. The energies are in GeV and each rate is in pb.

* `born_pb` is the complete tree cross section with coherent neutral
  exchange.
* `weak_open_pb` includes weak loops on the open lines, bosonic
  insertions and their on-shell subtractions. MadLoop computes the
  one-loop matrix elements and rational terms. The independent
  [Feynman calculation](../ew-pair-weak-reference/README.md) supplies
  the counterterms, retaining the light fermion masses. The photon part
  of the local vertices is removed along with the open-line photon loops.
* `closed_pb` contains the closed fermion loops and their own subtractions.
* `weak_pb` is the sum of the preceding two corrections. Add it once
  to a result that already includes the tree, the photonic virtual
  correction and the real photon rate. Do not add another contribution
  from closed fermion loops.
* `uv_pb` records the integrated single pole after renormalization.
  The script also checks both poles before integration.

For a beam with speed $\beta_i$ and outgoing fermion speed $\beta_f$,
let $z$ be the cosine between the incoming electron and the outgoing
fermion. The factor for the weak interference is

$$
 \delta\sigma_{\rm weak}
  = \frac{\beta_f}{32\pi s\,\beta_i}
     \int_{-1}^1 dz\,2\operatorname{Re}\overline{B^*V_{\rm weak}}.
$$

MadLoop averages the initial spins and sums final spins and colors. We
convert $\mathrm{GeV}^{-2}$ to pb with $389379338$. The integration
does not include QCD corrections, real weak bosons or top decays.

## Independent calculation

`probe.py` generates the three MadLoop projects with the
[weak loop selection and native rational terms](../ew-pair-weak-madloop/README.md).
It checks the expected loop and vertex counts. We use both CutTools
reduction orders with quadruple-precision integrands, check the return
codes and compare the native sum to all 16 spin assignments at a fixed
point. Every quadrature node uses a new call to the full MadLoop weak
calculation, including the angular dependence of the boxes.

At fixed energy, the local shifts and the closed fermion insertion
change only the coefficients of the neutral tree products. Their
unpolarized interference is at most quadratic in $z$. `rates.py`
reconstructs each of these polynomials at $0$ and $\pm0.79$ and checks
the remaining four angles of the independent reference grid. The
closed terms come from the
[MadLoop top calculation](../ew-fermion-pair-madloop/neutral.csv)
and the [bottom and muon calculation](../ew-pair-weak-madloop/closed.csv).
The script compares the complete correction at four common angles
against the previous independent MadLoop grid before integrating.

We use Gauss-Legendre quadrature with a change of variable that
approaches both endpoints cubically,

$$
 z=\frac{x(15-10x^2+3x^4)}8,\qquad
 \frac{dz}{dx}=\frac{15}{8}(1-x^2)^2,\qquad -1<x<1.
$$

We also repeat the calculation directly with $z=x$ to show the
sensitivity to the treatment of the endpoints. `rates.csv` uses the
transformed nodes. The program prints the differences from the linear
rule at the same orders, normalized to the integrated Born rate.

At 750 GeV the change in the muon correction from 32 to 64 points
was $3.36\times10^{-6}$ of the Born rate with the linear variable
and $1.66\times10^{-10}$ with the change of variable. This was the
largest change on the transformed grid. The order difference tests
numerical convergence, without providing a rigorous error bound.
Each channel used 336 quadrature points and 12 fixed-angle checks
on each grid. All three final states and both grids together gave
2,088 spin averages per reduction order. The tests use no angular
cuts or Monte Carlo sampling.

## Regeneration

Use [the same installation](../sm-loop-madloop/README.md) of MG5_aMC
3.8.1 and the official `loop_qcd_qed_sm` UFO as in the fixed-angle
tests. Use GNU Fortran and Python 3.9 or later with NumPy and the
MadGraph dependencies. Start in the repository root. Use absolute
paths without spaces.

```sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/ew-pair-nlo-madloop"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/weak-rates.XXXXXX")
cd "$work"
python3 "$ref/probe.py" "$MG5" "$UFO"
python3 "$ref/rates.py"
```

The first command needs an empty working directory. It writes the
generated projects, native reports and angular tables there. Use
`--reuse` on that command to scan existing projects again. With the
`raw-*.csv` and `warped-*.csv` tables in place, running only `rates.py`
repeats the on-shell subtraction and integrations.
