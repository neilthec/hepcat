# One-loop Standard Model checks against MadLoop

This test compares independent pointwise matrix elements. It generates the
crossed Higgs production reactions and gluon scattering reactions using
MadEvent output from MG5_aMC 3.8.1 in Feynman gauge. MadLoop uses CutTools
and OneLOop. No HEPCAT wave functions or loop coefficients enter MadLoop.
HEPCAT consumes model 1, the same input parameters and the same momenta.
MadLoop numbers are used only in the comparison.

## Running the test

Use an installed MG5_aMC 3.8.1, the official
[loop_qcd_qed_sm UFO](https://madgraph.mi.infn.it/Downloads/models/loop_qcd_qed_sm.tgz)
by H. S. Shao, Python 3.9 or later with MG5 dependencies, GNU Fortran,
Make and the native HEPCAT prerequisites. See the
[MadGraph electroweak calculation](https://arxiv.org/abs/1804.10017).
The UFO archive used here had SHA-256
`87ede03c1a9bfe938f5217d57f6e8b4482dd72bae9e999f09413f7f8124aa999`.
Use this model for the electroweak channels. The bundled QCD-only
`loop_sm` does not supply the required electroweak counterterms.
The internal MG test fixture `LoopSMEWTest` is also unsuitable for a
renormalized comparison. In particular the Z and photon mixing term is
needed for the crossed Z photon process.

From the HEPCAT root, set absolute paths without spaces. The UFO path
points to the extracted directory containing `CT_vertices.py`. The
scattering library uses COLLIER as in the [QED NLO examples](../../../Documentation/Source/QED-one-loop.md).

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
COLLIER_ROOT=/path/to/collier
b="$root/tests/results/sm-loop-build"
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release \
  -DHEPCAT_QED_NLO=ON -DCOLLIER_ROOT="$COLLIER_ROOT"
cmake --build "$b" -j1 --target hepcat-sm-loop hepcat_sm_scattering
testdir="$root/tests/checks/sm-loop-madloop"
work=$(mktemp -d "$root/tests/results/madloop-sm.XXXXXX")
cd "$work"
python3 "$testdir/generate.py" "$MG5" "$UFO"
lib="$b/libhepcat_sm_scattering.dylib"  # .so on Linux
python3 "$testdir/compare.py" --engine "$b/hepcat-sm-loop" --provider "$lib"
```

Generation starts in an empty directory and works on private copies.
To rerun only the comparisons, repeat the last command in the generated
directory. The driver recalculates every point and records the raw
outputs in text files and the residuals in `comparison.csv`.
Append e.g. `--cases gg aa za` to **both** commands to select just those
processes. For this subset only the executable is needed. Build
`hepcat-sm-loop` without the COLLIER options and omit `--provider`.

## Inputs and comparisons

Use zero widths, an identity CKM matrix, $1/\alpha=132.507$,
$\alpha_s=0.118$, $M_W=80.41900244575616$ and $M_Z=91.188$ GeV.
Set $v=2 M_W\sqrt{1-M_W^2/M_Z^2}/\sqrt{4\pi\alpha}$.
Use the same masses for the Yukawa couplings.

* For `gg`, `aa` and `za`, cross both daughter particles to the initial
  state. Scan Higgs masses 100, 125, 160, 200, 340, 400 and 800 GeV.
  In $t,b,c,s,u,d,e,\mu,\tau$ order the masses in GeV are
  173, 4.2, 1.3, 0.095, 0.00216, 0.00470, 0.0005, 0.105, 1.777.
  Compare the complex amplitude for every helicity using the one
  MadLoop color-flow coefficient `JAMPL`. This uses a single common
  minus sign for the crossed polarization convention and removes a
  factor of two for the gluon pair because MadLoop factors out
  $\mathrm{Tr}(T^aT^b)=\delta^{ab}/2$ and HEPCAT factors out
  $\delta^{ab}$. There is no fitted phase.
* For gluon scattering, use $m_h=125$ GeV and six different test quark
  masses 173, 4.7, 3.5, 2.5, 1.5, 1.0 GeV in $t,b,c,s,u,d$ order.
  These deliberately nondegenerate masses test coherent flavor sums.
  In `ggaa0` the last four masses are zero. The four quarks still
  contribute. Compare the separate color-summed helicity squares and
  the independently computed unpolarized result. The scattering angle
  is measured from the first incident gluon to the first outgoing leg.
  The points have $\cos\theta=0.6,0,-0.35,0.8$ at 100 GeV for
  `ggaa`, `ggaa0`, at 250 GeV for `ggza`, `ggzz`, `ggww`, and at
  300 GeV for `gghh`. The fifth point is at 400 GeV and
  $\cos\theta=0.3$ except for `gghh`, where it is 0.6.

The color and spin sums in the CSV file include neither averages nor
identical-particle factors. Multiply the raw MadLoop spin sum by its
`IDEN` to obtain these numbers. This factor is 256 for $gg\to h$,
4 for $\gamma\gamma\to h$, 6 for $Z\gamma\to h$ and 256 times the
identical-particle factorial for gluon scattering. MadLoop's fixed
helicity values already remove the initial spin average. Match states
using the generated helicity table, including the reversed ordering for
$W^-$. The fixed error for one point is the maximum absolute difference
over helicities divided by the largest absolute reference at that point.
This remains meaningful when a helicity vanishes. The pole ratio is the
largest absolute pole contribution across the raw rows divided by the
raw unpolarized finite value. The driver checks all three residuals at
$10^{-8}$, requires status 120 and checks MadLoop's spin sum separately.

### Precision choices

Use CutTools mode 4 and disable helicity and loop filtering. After
initialization the Fortran driver sets the OneLOop on-shell tolerance
to $10^{-10}$ GeV$^2$. Its default $10^{-6}$ GeV$^2$ is larger than
the electron mass squared in this scan. Use the scattering energy for
the scattering scale. For the decays we use $\mu_R=2M_W$, so the
mixing logarithm has the nonzero value $\log(1/4)$. This keeps its
argument exactly representable even where the generated
`MP_REGLOG` in MG5_aMC 3.8.1 uses a default-kind complex conversion.
The scattering run uses `ImprovePSPoint=1` to conserve the angle at
$\cos\theta=0$ when restoring exact external mass shells. These
choices require no changes to the generated loop expressions.

### Isolating the Higgs contribution

In a new empty directory run the following to compare MadLoop's
$gg\to ZZ$ results with and without the intermediate Higgs.

```sh
python3 "$testdir/generate.py" "$MG5" "$UFO" --cases ggzz ggzzbare
python3 "$testdir/compare.py" --reference-only --cases ggzz ggzzbare
```

The diagnostic uses `g g > z z / h [noborn=QCD]` for the second
calculation. At 250 GeV and $\cos\theta=0.6$, the incoming momenta
are $(125,0,0,\pm125)$ GeV. The first $Z$ has momentum
$(125,0.8p,0,0.6p)$ with $p=\sqrt{125^2-M_Z^2}$. The spin and
color averaged squares before the identical-particle factor are
$1.993043702617\times10^{-4}$ and $2.098466137778\times10^{-4}$,
respectively. The difference includes interference. The
`--reference-only` option writes `madloop-only.csv` and makes no
HEPCAT comparison.
