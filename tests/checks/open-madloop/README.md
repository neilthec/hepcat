# Open quark lines in MadGraph and MadLoop

These files are independent numerical checks for HEPCAT. The generator
uses MG5_aMC 3.8.1 and its bundled `loop_sm` UFO. It calls MadLoop
`[virt=QCD]` for the virtual amplitudes and MadGraph for the real
emission trees. No HEPCAT amplitude enters the generation.

## Reproduction

In the repository root, set `MG5` to the absolute path of a local
MG5_aMC 3.8.1 installation with CutTools and a Fortran compiler.

~~~sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
mkdir -p tests/results/open-ml
cd "$(mktemp -d tests/results/open-ml/run.XXXXXX)"
python3 "$root/tests/checks/open-madloop/reference.py" "$MG5"
~~~

The first run copies MG5 into this empty scratch directory. The script
shares the installation helper from `../sm-current-madloop/compare.py`.
Run the same command without the MG5 argument to repeat the scans on
existing builds. The four CSVs are written to the working directory.
The script keeps the process cards, build logs and raw outputs there.

## Physical inputs

Energies and masses are in GeV, invariants in $\mathrm{GeV}^2$.
The `loop_sm-no_widths` card has zero widths, $M_Z=91.188$,
$M_h=125$, $m_t=y_{mt}=173$, $1/\alpha=132.507$ and
$G_F=1.16639\times10^{-5}\,\mathrm{GeV}^{-2}$. It gives
$M_W=80.41900244575616$. The coupling $\alpha_s=0.118$ stays fixed
as $\mu_R$ changes. The bottom pole mass and its Yukawa mass input
(`MB` and `ymb`) vary together over 4.7, 20 and 38. The other four
quarks and the electron are massless. For the three-parton virtual
test only, the script sets both bottom masses to zero **before** UFO
restriction, leaving five massless quarks and the massive top. The
`loop_sm` coupling counterterm includes the heavy top decoupling term.

The virtual results use the model's 't Hooft-Veltman setting
(`lhv=1`), its on-shell heavy quark mass and Yukawa counterterms, and
MadLoop's native Laurent convention. The two-body massless test fixes
this convention explicitly. At $\mu_R=M_Z$ it gives
$(-2,-3,\pi^2-8)$ in the normalized columns described below.

## Reading the tables

For each process, `born` is the squared tree amplitude summed over
final spins and colors. The initial spin divisor is 1 for the scalar,
3 for the Z and 4 for the lepton pair. No flux, phase space, integrated
subtraction or real-emission terms enter the virtual columns.

The `raw_double`, `raw_single` and `raw_finite` columns are MadLoop's
signed $2\,\mathrm{Re}\,\overline{\mathcal M_0^* \mathcal M_1}$
coefficients of $\epsilon^{-2},\epsilon^{-1},\epsilon^0$ after UV
renormalization. They come from `ANS(3,0)`, `ANS(2,0)` and `ANS(1,0)`
in `SLOOPMATRIX_THRES`, with `born` from `ANS(0,0)`. This projection
cannot check the complete complex amplitude. Each virtual point is run
at $\mu_R/Q=1/2,1,2$, where $Q$ is the total center-of-mass energy.

* `virtual.csv` contains $h\to b\bar b$, $Z\to b\bar b$,
  $Z\to u\bar u$ and $e^+e^-\to t\bar t$. The last three columns
  divide the raw coefficients by `born` times $\alpha_s C_F/(2\pi)$,
  $C_F=4/3$. In scattering the positron travels along $+z$ and
  `cosine` is $\cos\theta(e^+,t)$. In a decay it gives the direction
  of the quark relative to $+z$ in the parent rest frame.
* `gluon.csv` contains the virtual $Z\to u\bar u g$ results with
  $(p_1,p_2,p_3)=(p_u,p_{\bar u},p_g)$ and $s_{ij}=2p_i\cdot p_j$.
  The last three columns divide by `born` times $\alpha_s/(2\pi)$,
  leaving **all** color factors visible. The double pole is
  $-(2C_F+C_A)=-17/3$. The file retains the finite interference
  separately from the pole test.
* `real.csv` contains the tree results for $h,Z\to b\bar b g$.
  Here $s_{13}=2p_b\cdot p_g$ and $s_{23}=2p_{\bar b}\cdot p_g$
  exclude the quark mass squared. `born` is the full real-emission
  matrix element squared including the strong coupling.

## Precision check

MadLoop uses CutTools with the loop and helicity filters disabled.
Every virtual point runs in forced double precision (code 110) and forced
quadruple precision (code 120). Neither mode supplies an automatic
stability classification. `virtual.csv` uses native double precision.
`gluon.csv` uses the native quadruple-precision result. All independent
comparisons use unmodified MadLoop output.

For the massive quarks, the generated `Source/MODEL/model_functions.f`
in this release contains two conversions in `MP_REGLOG` of the form

~~~fortran
ARG=CMPLX(REAL(ARG,KIND=16),0.0E0_16)
~~~

Without the result kind, `CMPLX` returns a default complex value. With
the compiler used here this rounds the real argument $r=m^2/\mu_R^2$
to single precision before taking its logarithm. The coefficient of
$\log r$ from the two external quark field factors is 3 in the
normalization of `virtual.csv`. The Higgs Yukawa counterterm adds
another 3. Consequently the predicted shift in the finite coefficient
is $3\log(\mathrm{float32}(r)/r)$ for the vector currents and twice
that for the scalar current. The pole coefficients are unchanged. The predicted and observed shifts
agree within $5.0\times10^{-15}$ across all 30 rows.

`precision.csv` diagnoses this effect separately. It records both
native finite terms and a replay with `KIND=16` added to the two
`CMPLX` conversions in the scratch copies of `MP_REGLOG`. The
script rebuilds the model libraries and restores the original source
and libraries afterward. The installed MG5 files are untouched.
`observed_shift` is native quadruple precision minus this replay.
For $h\to b\bar b$, $m_b=4.7$ and $\mu_R=125$, native double precision
gives 41.20728421891078, native quadruple precision gives 41.20728425409423
and the replay gives 41.20728421890971. Across the 30 rows the largest
absolute differences between native double precision and the replay
in the normalized finite, single-pole and double-pole coefficients are
$1.12\times10^{-12}$, $6.36\times10^{-14}$ and $4.45\times10^{-16}$,
respectively. Small differences can arise on other platforms.
