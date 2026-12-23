# Independent MadFKS integrals for massive quark pairs

At 500 GeV the four reactions below had negative fixed-order sums in the
on-shell calculation even after admitting an additional gluon jet. We
repeat the **whole integral** with MG5_aMC 3.8.1. The comparison includes
the change of quark Yukawa scheme, the virtual terms, photon and gluon
radiation and their subtraction. The stock massive-beam problem is
[recorded separately](../native-top/higgs-beams.md).

## Results

Cross sections at 500 GeV are in $10^{-9}$ pb. The first two columns
use on-shell Yukawa couplings. The last two run the Yukawa masses
to 500 GeV in QCD. All four columns include the EW correction.

| Reaction | HEPCAT on shell | MadFKS on shell | HEPCAT running | MadFKS running |
|---|---:|---:|---:|---:|
| $hh\to u\bar u$ | −1.6887 ± 0.0039 | −1.6976 ± 0.0034 | 0.8270 ± 0.0017 | 0.8213 ± 0.0025 |
| $hh\to d\bar d$ | −5.445 ± 0.018 | −5.501 ± 0.014 | 5.2976 ± 0.0076 | 5.281 ± 0.011 |
| $hh\to s\bar s$ | −211.3 ± 5.4 | −224.0 ± 5.4 | 2333.3 ± 2.3 | 2327.8 ± 3.5 |
| $\gamma h\to u\bar u$ | −0.260 ± 0.064 | −0.229 ± 0.070 | 2.029 ± 0.028 | 2.016 ± 0.024 |

Both angular resolutions reproduce all four sign changes. With running
masses, the largest absolute differences in combined sampling errors
are 1.89 against direct HEPCAT integration, 1.01 against n_calchep and
2.25 against MadEvent. The largest on-shell difference is 2.45 errors.
The two resolutions differ by at most 0.31 errors for the running
totals and 0.71 on shell. The largest individual discrepancy is the
electroweak contribution in photon-Higgs scattering, 2.72 errors in
the main calculation and 0.43 in the repeat. These uncertainties
describe sampling only.

All 24 runs passed the 20 native pole checks. No production iteration
was discarded. MadLoop reported 581,730 production calls and no
unresolved points. The separate fixed-angle comparison at 300, 500 and
800 GeV gave a maximum finite difference of $2.56\times10^{-7}$ of
the Born square or less, falling below $4.02\times10^{-14}$ with
forced high-precision rescue. All 48 counterterm checks passed.

## What is independent?

MadGraph generates the tree and real amplitudes. MadLoop generates the
virtual amplitudes. Each run calls `bin/calculate_xsect NLO` with its own
FKS sectors, soft counterevents, phase space, integration grids and seed.
None of the HEPCAT amplitudes, SPINAS weights, subtraction terms, hard
samples or integrated results enter that calculation. We match parameters,
renormalization and measurement. This uses private, corrected exports.
The installed generator is left alone.

* **QCD.** Use the massive up-type or down-type slot of `loop_sm`
  with the requested pole mass and charge. At this order in these reactions
  there is no flavor-changing interaction or closed flavor sum. We keep
  the pole mass in every kinematical quantity. The control uses the
  original Yukawa coupling and counterterm. For the running calculation we
  supply the [CRunDec masses](../yukawa-inputs/crundec.tsv) to the Yukawa
  parameters and change the finite part of the [two scalar counterterms](../yukawa-reference/README.md)
  in a copy of the UFO before generation. With $C_F g_s^2/(16\pi^2)$
  removed the new coefficient is $3\log(\mu_y^2/\mu_R^2)$.
  MadLoop inserts it at each vertex. The result includes the Born term.
* **Electroweak.** Use the actual flavor and the full massive spectrum of
  model 1 with zero widths. Keep the tree, loop and rational terms of
  `loop_qcd_qed_sm`. Its stock UV prescription assumes massless light
  fermions. We replace those UV terms with [independent on-shell
  variations](../../checks/neutrino-boson-madloop/pair_terms.py) at the
  external poles and Thomson charge, including the tadpole terms.
  [The local insertion](ew-ct.f) checks its spin-summed tree against
  MadGraph and adds finite and single-pole contributions before the
  native pole test. Veto only FKS contribution type 2 (the standalone
  Born cross section). Keep the original Yukawa couplings throughout
  this correction, including the Born factors in subtraction. The same
  electroweak integral enters both comparisons at a given resolution.
* Add the two signed results once, with errors in quadrature. Use the
  final signed line of `res_1.txt`, including negative contributions.
  The absolute integral used to optimize sampling would give the wrong
  observable. The EW error cancels in the **change** between schemes.
  The two HEPCAT hosts share one hard sample with each other. Each
  comparison to MadFKS uses the full uncertainty of that host.

The comparison is independent of HEPCAT but tests a matched renormalization
prescription. It does not test whether an unmodified UFO implements that
prescription. The scope here is two neutral colorless beams ($hh$ or
$\gamma h$) producing a massive quark pair, with these four channels tested.
The [earlier 197-family survey](../README.md) used a separate integration
of MadGraph and MadLoop matrix elements with a different measurement.

## Measurement and numerical checks

Use unpolarized beams, no PDFs, $\sqrt{s}=500$ GeV,
$\mu_R=\mu_F=Q_{\rm ES}=M_Z$, $\mu_y=500$ GeV, $e=0.31333$,
$g_s=1.117$ and the model-1 masses and mixing. Match the native running
strong coupling at $M_Z$ as in the [photon-fusion comparison](../native-top/README.md).
The two 250 GeV beam settings specify the invariant energy. For
$\gamma h$ the actual incoming energies are 234.375 and 265.625 GeV.

[The measurement](measurement.f) boosts the first tag into the quark-pair
rest frame without rotating the axes and requires $|\cos\theta^*|<0.8$.
Keep radiation up to 10 GeV. Veto harder photons. For harder gluons,
require each incoming to bare-quark momentum transfer squared to be
below $-250\ {\rm GeV}^2$ and two distinct tagged anti-$k_t$ jets
($R=0.6$, $p_T\geq40$ GeV) after clustering. A third jet is allowed.
This is a finite-mass partonic benchmark. The bare-tag cut is not a
prescription for taking the quark masses to zero.

1. Evaluate the consistency checks with $(p_1+p_2)^2$ for massive beams.
   Generate the independent pole-test beam energies with the two-body
   mass difference. The native flux and physical phase-space bounds
   are unchanged.
2. Preserve 16 decimal places when the generated parameter writer
   serializes the card. Seven significant digits spoiled the cancellation
   of light-mass poles. Keep the native pole tolerance of $10^{-5}$.
   The EW export allows automatic rescue and restores shell arguments
   within $10^{-9}\ {\rm GeV}^2$ in quadruple-precision scalar integrals.
3. Use [stable massive eikonal logarithms and emission angles](../native-top/run.py).
   Repeat both orders with independent samples at two technical angular
   resolutions. The larger strip tests sensitivity to the region near
   the quark direction. The physical cuts stay fixed.
4. The aggregate ME/ME-limit diagnostic multiplied the soft counterevent
   by the real-event Jacobian while the split-order check used the
   counterevent Jacobian. [Replay both](soft-check.py) at the original
   diagnostic seed 32. With the latter Jacobian in both tests we require
   that event and counterevent sums agree with their separate orders at
   all ten energies. Only the test executable changes. The aggregate
   originally flagged 204 of 4,800 trials. The
   corrected sum and the individual order both passed all 4,800 trials.
   The diagnostic seeds repeat across exports, unlike the production seeds.

## Sampling the narrow angular region

The first on-shell runs differed from the HEPCAT totals by 2.96 and 2.93 sampling errors for the up and
down pairs in Higgs fusion. We increased the grid training for all four
reactions. In the up case MINT rejected iteration four because its
fractional uncertainty exceeded 30 percent. We retain the signed
MadFKS result and the rejection count in the report.

We then sampled the small-angle region more densely. This exposed
large fluctuations in the generated external pole. See the
[original pole runs](original-pole.tsv) including both maps, the
[soft diagnostic](original-soft.tsv) and the rejected iteration counts.
These are diagnostic data, excluded from the final estimates. The
`--raw-pole` option is provided only to reproduce the problem. For
example, repeat fixedOS and fixedMS with the same seeds and that option.

For an outgoing on-shell emitter $p$ and a massless outgoing $k$, expand
the following square to verify the equality,

$$
 (p+k)^2-m^2=2p\cdot k
 =\frac{E_k}{E_p}\left(m^2+
 \left|\boldsymbol p-\frac{E_p}{E_k}\boldsymbol k\right|^2\right).
$$

The first expression can have the wrong sign in double precision.
The last expression adds nonnegative numbers. In the private real
matrix we identify external wave functions by following their slots.
We specialize the emitted HELAS routine only when both inputs are
outgoing external particles, the vector is massless and the internal
and external fermion masses match. The spin and color numerators,
width term, initial-state and internal exchanges are unchanged.
[Testing the emitted expression](check-pole.py) at 168 points including
$1-\cos\theta=10^{-13}$ against 70-digit arithmetic reduced the maximum
relative error from 1.41 on the laptop and 1.83 on the cluster to below
$4.45\times10^{-16}$ on both machines.

For all production runs we sample the log of the angular variable for
each massive final emitter. With $z=(1-\cos\theta)/2$, lower endpoint
$c$, and $r=m_j^2/s$, use

$$
 L=\log\frac{1+r}{c+r},\qquad z=(c+r)e^{Lx}-r,\qquad
 \left|\frac{d\cos\theta}{dx}\right|=2L(z+r).
$$

The map covers $c\le z\le1$ for $0\le x\le1$. It resolves the scale
$m_j^2/s$ even before adaptation. Apply the same map to the real event
and counterevent and leave the soft diagnostic unchanged. The two
resolutions have separate production seeds. The native shift in the
last two columns uses the two QCD integrals. It excludes the common
electroweak error, which cancels in this difference.

## Reproduce

Use Python 3.10 or later, mpmath, NumPy, SymPy, GNU Make, gfortran with
real kind 16, g++, and MG5_aMC 3.8.1 with CutTools and IREGI. Provide an
unpacked EW UFO with the massive restriction card. Keep the checkout,
model files and validation helpers together. Use absolute paths without
spaces and a fresh scratch directory outside MG. Each invocation creates
its own copy. From the repository root in Bash run

```bash
set -euo pipefail
mg=/path/to/MG5_aMC_v3_8_1
ufo=/path/to/loop_qcd_qed_sm
d=$PWD/tests/SM-1-loop-inventory/native-yukawa
w=$PWD/tests/results/native-yukawa
mkdir -p "$w"
cases=(hhu hhd hhs Ahu)
for i in 0 1 2 3; do
  base=(python3 -B "$d/native.py" "$mg" "${cases[$i]}" --log-angle)
  "${base[@]}" --work "$w/fixedOS-$i" --points 524288 --seed $((152101+i)) --grid 16384 --on-shell
  "${base[@]}" --work "$w/fixedMS-$i" --points 524288 --seed $((156101+i)) --grid 16384
  "${base[@]}" --work "$w/fixedEW-$i" --points 65536 --seed $((162101+i)) --grid 4096 --order QED --ufo "$ufo"
  "${base[@]}" --work "$w/scanOS-$i" --points 262144 --seed $((166101+i)) --grid 8192 --exponent 12 --on-shell
  "${base[@]}" --work "$w/scanMS-$i" --points 262144 --seed $((170101+i)) --grid 8192 --exponent 12
  "${base[@]}" --work "$w/scanEW-$i" --points 32768 --seed $((174101+i)) --grid 4096 --exponent 12 --order QED --ufo "$ufo"
done
python3 -B "$d/audit.py" "$w"/{fixed,scan}{OS,MS,EW}-{0..3} > "$w/native.tsv"
python3 -B "$d/soft-check.py" "$w"/{fixed,scan}{OS,MS,EW}-[0-3]/ref*/ > "$w/soft-replay.tsv"
python3 -B "$d/check-pole.py"
python3 -B "$d/ew-check.py"
python3 -B "$d/ew-point.py" "$w"/fixedEW-[0-3]/ref*/ > "$w/ew.log"
python3 -B "$d/ew-point.py" --qp "$w"/fixedEW-[0-3]/ref*/ >> "$w/ew.log"
grep -E '^(hh|Ah) ' "$w/ew.log" > "$w/ew-points.txt"
python3 -B "$d/compare.py" "$w/native.tsv" > "$w/comparison.tsv"
proc=$w/fixedMS-0/refhhu/SubProcesses/P0_hh_ttx
gfortran -I"$proc" "$d/measurement.f" "$d/check-measurement.f90" \
  "$proc/fastjetfortran_madfks_core.o" "$proc/fjcore.o" -lstdc++ -o "$w/check-tags"
"$w/check-tags"
```

Each job trains for three iterations of the specified grid size and
requests four production iterations. MINT adapts the fraction
of virtual calls. The EW starting fraction is 0.05. [The audit](audit.py)
checks the actual seed, input cards, sectors, pole and soft reports and
MadLoop stability counters. [The comparison](compare.py) uses the central
samples of [the direct calculation](../yukawa-orders.tsv), the matching
[on-shell control](../jet-orders.tsv) and the first high-statistics
[host pairs](../yukawa-hosts.tsv). The direct photon-Higgs entry uses
the mean and standard error of eight runs. Pulls use the first result
minus the second divided by their combined sampling error. The script
flags a discrepancy at four combined errors and checks completeness
without imposing a sign on any integral.

To check the archived data alone, run `python3 -B tests/SM-1-loop-inventory/native-yukawa/compare.py`
from the repository root. See [native results](native.tsv),
[comparisons](comparison.tsv), [soft replay](soft-replay.tsv) and
[fixed points](ew-points.txt). The fixed-point columns are beam, quark,
energy in GeV, cosine, MadLoop status, and absolute Born, single-pole
and finite differences in Born units against the [standalone EW
points](../../checks/neutral-charged-madloop/ew-averaged.csv).
The fixed-point replay checks the interface to the same renormalization
prescription. It is separate from the independent cross-section test.

The [MG5_aMC description](https://arxiv.org/abs/1405.0301) and the
[complete NLO extension](https://arxiv.org/abs/1804.10017) describe the
native framework. The massive-beam changes and the matched counterterms
documented above belong to this validation.
