# Standalone MadLoop and MadEvent checks

This test uses a private copy of MG5_aMC 3.8.1. It builds the one-electron
comparison model from the native test's `qedmodel.py`. The matrix elements
on the two sides are generated independently. MadLoop uses CutTools, and
HEPCAT uses its two-component spinor integrands and COLLIER. Only the
external test programs read the MadGraph numbers.

Build the HEPCAT library with `HEPCAT_QED_NLO=ON` first. Use a Python 3.9+
environment with NumPy and the dependencies of MadGraph, a C++17 compiler,
GNU Fortran, and Make. The following commands start in the repository root.
Set `MG5` to the location of the installed distribution and `NLO_BUILD` to
the directory containing the built `libhepcat_qed_nlo` shared library.
Use absolute paths without spaces for MadGraph.

```sh
root="$PWD"
MG5=/absolute/path/to/MG5_aMC_v3_8_1
NLO_BUILD=/absolute/path/to/hepcat-nlo-build
mkdir -p tests/results
scratch=$(mktemp -d "$root/tests/results/madloop.XXXXXX")
cd "$scratch"
sh "$root/tests/checks/qed-nlo-madloop/run.sh" "$MG5" "$NLO_BUILD"
```

The script requires an empty working directory. It copies the generator,
builds the private UFO, then runs both tests. The first build of CutTools
and IREGI can take several minutes. MG5 3.8.1 may mention an old
Fortran compiler while exporting the charged processes. The generated
counterterm name contains an invalid minus sign. `scan.py` escapes this
identifier and rebuilds the generated sources. Compiler failures at this
stage stop the check. The generator installation is unchanged.

## Five charged reactions

Use units of GeV with \(m=\mu=1\), \(\sqrt{s}=2.5\), and
\(\alpha^{-1}=137.035999084\). Each file contains 16 Gauss-Legendre
nodes. The angle is between the first incoming and first outgoing legs.
Here `e`, `E`, and `a` denote the electron, positron, and photon.

| File | Physical order | Cosine interval |
| --- | --- | --- |
| `ann.tsv` | `eEaa` | [-1, 1] |
| `inv.tsv` | `aaeE` | [-1, 1] |
| `com.tsv` | `eaea` | [-1, 1] |
| `ee.tsv` | `eeee` | [-0.8, 0.8] |
| `ep.tsv` | `eEeE` | [-0.8, 0.8] |

MadLoop runs in mode 4 with exact helicity sums. Each sample must return
status 120. The columns give the cosine, mapped integration weight,
Born square, finite part of \(2\operatorname{Re}(T^*L)\), and its
single and double poles. Couplings and the incoming spin average are
included. Flux, phase space, and identical-particle factors must still
be applied to compute rates. The code verifies and removes MadGraph's
final-state factor for identical electrons and identical photons.

The comparison checks both HEPCAT implementations of the Born square,
the finite term, the single pole and the absence of a double pole.
It records maximum relative discrepancies and the maximum absolute
double pole. These are checks of the virtual contribution. They do
not include the charged real-emission or soft subtraction terms.

## Light by light

`light.mg5` generates the loop-induced photon reaction in MadEvent.
The beams each have energy 0.5 GeV, so \(\sqrt{s}=m=\mu=1\) GeV. There
are no angular or transverse-momentum cuts. MadLoop uses the stability
test and precision rescue (`CTModeRun = -1`, threshold \(10^{-3}\)).
The survey uses seed 1208, 180 requested points, three iterations and
a target relative accuracy of 0.001. Check the actual Monte Carlo
uncertainty and evaluation count in `light.dat`.

The HEPCAT calculation separately integrates the spin-averaged loop
square using the full-range nodes and the phase-space factor
\(1/(64\pi s)\), including \(1/2!\) for identical final photons. Rates
are converted with \(389379660\) pb per \(\mathrm{GeV}^{-2}\). The
driver reports the difference in units of MadEvent's statistical error
and stops for a difference greater than five such errors. This is the
leading loop-induced rate for four photons.

## Checking angular convergence

To repeat the comparisons at 32 nodes after a successful run, stay in
the same scratch directory. This writes the new tables to a separate folder
and reuses the independent MadEvent survey.

```sh
python3 "$root/tests/checks/qed-nlo-madloop/scan.py" --reuse --nodes 32 --output order32
(cd order32 && ../compare-nlo "$root/models" 32 ../light.dat)
```
