# Independent MadGraph5_aMC QED cross sections

Run from the HEPCAT repository root with a clean MG5_aMC 3.8.1 installation,
its Python dependencies, GNU make and a Fortran compiler. For the five
charged four-point reactions, run

```sh
python3 -B tests/checks/qed-nlo-native/run.py /path/to/MG5_aMC
```

The following examples run the charged five-, six- and seven-point sets.
The first two letters are the incoming particles. An electron, a positron
and a photon are denoted by `e`, `E` and `a`, respectively. The sets count
each charge-conjugate reaction and permutation only once. Pure-photon
reactions have no Born amplitude and require a separate loop-square check.

```sh
python3 -B tests/checks/qed-nlo-native/run.py /path/to/MG5_aMC \
    --channels eEaaa eaeaa aaeEa eeeea eEeEa eaeeE \
    --work tests/results/native-five --virtual-fraction 0.01 \
    --sample 49057 4096 3 32768 5

python3 -B tests/checks/qed-nlo-native/run.py /path/to/MG5_aMC \
    --channels eEaaaa eaeaaa aaeEaa eeeeaa eEeEaa eaeeEa aaeeEE eEeeEE eeeeeE \
    --work tests/results/native-six --virtual-fraction 0.01 \
    --sample 49054 2048 3 8192 5

# Seven points. Each group writes to its own work directory.
python3 -B tests/checks/qed-nlo-native/run.py /path/to/MG5_aMC \
    --channels eEeEaaa eaeeeEE --work tests/results/native-seven-a \
    --single-grid --collier /path/to/COLLIER

python3 -B tests/checks/qed-nlo-native/run.py /path/to/MG5_aMC \
    --channels eEaaaaa eeeeeEa --work tests/results/native-seven-b \
    --single-grid --collier /path/to/COLLIER --all-loop-helicities

python3 -B tests/checks/qed-nlo-native/run.py /path/to/MG5_aMC \
    --channels eaeeEaa --work tests/results/native-seven-c \
    --single-grid --collier /path/to/COLLIER --all-loop-helicities \
    --ninja /path/to/ninja/lib

python3 -B tests/checks/qed-nlo-native/run.py /path/to/MG5_aMC \
    --channels eaeaaaa aaeEaaa eeeeaaa aaeeEEa eEeeEEa \
    --work tests/results/native-seven-d --single-grid \
    --collier /path/to/COLLIER --all-loop-helicities \
    --ninja /path/to/ninja/lib --collier-first \
    --strict-poles --mixed-precision-rescue
```

The default scratch directory is `tests/results/qed-nlo-native`. It must be
empty or absent. Each call uses a private copy of MadGraph and builds
CutTools. Select a subset with `--channels`. Each generated job runs
on one core. Separate calls require separate scratch directories. To
prioritize COLLIER with CutTools for rescue, add `--collier /path/to/build`
where the directory contains `libcollier.a` and `modules/`. This changes the
loop reduction library while leaving the MadGraph amplitudes and MadFKS
integration in place. A comparison against a second COLLIER user then
shares the tensor integral library.

With a Ninja installation, add `--ninja /path/to/ninja/lib` for Ninja,
then COLLIER if requested, then CutTools. Use `--collier-first` with
both libraries to put COLLIER first. The Ninja directory should contain
`libninja.a`, `libavh_olo.a` and the module `../include/mninja.mod`.
For expensive exports the option `--all-loop-helicities` evaluates all
loop helicities directly, skipping the startup search for helicities
that vanish. The virtual interference always sums helicities exactly.
The final group asks MadLoop for a tighter virtual accuracy of
`1e-10` during the standalone infrared pole test (`--strict-poles`).
This is useful when the pole coefficient is small compared with the
finite part. With `--mixed-precision-rescue`, MadLoop can retain the
double-precision loop numerator when it retries the integral reduction
in quadruple precision. This can substantially reduce the time spent
on these retries. The relative pole tolerance stays at `1e-5`, the
runtime virtual precision setting stays at `1e-3`, and the same
MadFKS subtraction is used in every group.

## Kinematics and acceptance

The mass is 1 GeV, the inverse on-shell fine structure constant is
137.035999084, and the renormalization and Ellis-Sexton scales are 1 GeV.
For `n` outgoing charged particles, the center-of-mass energy in GeV is
`max(2.5, n + 0.5)`. The beam settings on the MG card fix the invariant
`s = 4 ebeam1 ebeam2`. The actual incoming momenta include the masses.
For instance, at 2.5 GeV the electron and photon energies are 1.45 and
1.05 GeV.

* For four or more charged legs, require `abs(cos(theta)) < 0.8` on every
  outgoing charge in the incoming center-of-mass frame. This includes
  Møller and Bhabha scattering. The four-point pair production,
  annihilation and Compton tests are inclusive.
* From five through seven points count photons with energy at least
  `0.1 (sqrt(s) - n m)`. Require at least the number of outgoing
  photons in the Born reaction. In the real-emission contribution
  any photon can be the extra photon. These same cuts apply to
  mapped subtraction events. There is no photon dressing.

The reaction inventory and these kinematics are shared with the HEPCAT
integration hosts. No HEPCAT amplitudes or interpolation data are read.

## What the comparison tests

The script sets the Born squared coupling order to twice the number of
legs minus four, requests `[QED]` and calls `calculate_xsect NLO`.
MadGraph supplies the Born and real-emission amplitudes. MadLoop supplies
the virtual interference, and MadFKS handles local and integrated
subtraction and fixed-order integration. This one-species comparison uses
a custom QED model and an adapted phase-space generator.

* `qedmodel.py` constructs a one-lepton UFO from the installed
  `loop_sm` model. It retains the electron-photon tree interaction and
  adds the on-shell counterterms and Abelian rational vertices. The
  remaining unused particles do not interact. The active light-quark
  count is set to zero. For rational terms see Ossola, Papadopoulos
  and Pittau, [arXiv:0802.1876](https://arxiv.org/abs/0802.1876).
* `bootstrap.py` retains the empty QCD order slot required by MadFKS
  indexing and removes initial splittings that change a prescribed
  massive beam species. There are no parton distributions. `run.py`
  repairs generated counterterm identifiers, preserves double precision
  in the parameter card and uses the physical incoming masses and scale
  in the standalone pole check.
* `fixed_beam.py` handles radiation from massive incoming charges.
  These sectors have a soft singularity and no collinear pole. For an
  emitted photon with `xi = 2 E_gamma / sqrt(s)`, generate the remaining
  two to five particles at invariant mass squared `s (1 - xi)` and boost
  them back to the incoming center-of-mass frame. At each step draw a
  daughter direction and, for more than two remaining particles, the
  invariant mass squared of the remaining system. Multiply the two-body
  phase spaces and invariant-mass Jacobians. The Born counterevent uses
  the same coordinates at the full energy. The FKS checks use
  `s = (p1 + p2)²` including the incoming masses. The two-photon initial
  state needs no such adaptation.
* By default, the Born integration uses MadFKS channels. Optional
  `--isotropic-born` gives all charts the same recursive Born coordinates
  while retaining the MadFKS channel weights. With `--single-grid` the
  common chart is integrated once with unit channel weight. This uses
  the partition of unity for charts having identical support. All
  incoming and outgoing FKS radiation sectors remain active. These
  alternative grids are diagnostics for this fixed-energy,
  nonresonant model. Compare independently converged samples.

To test the phase-space changes independently, run
`python3 -B tests/checks/qed-nlo-native/check_mapping.py /path/to/MG5_aMC`
with NumPy and gfortran installed. This compiles the modified recoil map
with the installation's two-body generator and boost. It checks on-shell
conditions and total momentum at the soft limit and 500 random recoils
per channel, compares Born volumes against a recursion in the opposite
order, and checks the massless real-emission normalization analytically.

## Samples, checks and timings

`--sample SEED GRID GRID_ITERS POINTS ITERS` requests a training budget
followed by production. Repeat it with distinct seeds for independent
estimates. MadFKS rounds the requested counts. The default initial
virtual fraction is 1 at four and five points and 0.01 at six and seven points.
MINT subsequently adapts this fraction. Without explicit samples, five
points uses seed 49053 with the budget in the example. Six points uses
seed 49054 as above. At seven points the default uses seeds 49121 through
49124, each with three 1024-point grid iterations and four 4096-point
production iterations. We keep the signed MadFKS result for each seed.
With seven legs we average the independent grids equally, even for custom
seeds. Use the same budget for each. We report the larger of the propagated
error and the standard error from the spread of the grids. A few rare
events can increase both the result and its uncertainty.
Select the reduction library and Born grid separately. Four points runs a pilot with seed 31029, then
two production samples with seeds 31030 and 85117, each with three
4096-point grid iterations and six production iterations requesting
262144 and 500000 points, respectively. The pilot is excluded from the
inverse-variance combination of production estimates. Use `--pilot-only`
to exercise the setup. Its small budget can severely undertrain a
multichannel grid at high multiplicity. Never quote it as a rate.

The driver checks that every incoming charge has an FKS sector and
each distinct outgoing charged species is represented after MadFKS
merges identical particles. Each export requires 20 passing pole checks,
no failed pole checks and
a passing soft test for every FKS sector. For subsequent samples of the
same export, the driver checks those logs, reuses the executable with
`--nocompile` and starts a fresh integration grid. It verifies every
sample’s requested seed and budget in the corresponding run banner.
The diagnostics are copied to
`*.checks`. A passing sector can have nonzero individual soft-test
residuals. `cross_sections.csv` uses the signed total in pb from
`res_1.txt`. `launch_times.csv` records wall time from the start to the
end of each `calculate_xsect` invocation. To extract the CPU times for
training and production alone, run

```sh
python3 -B tests/checks/qed-nlo-native/analysis.py tests/results/native-six/NLO_*/Events/run_*
```

The report includes MadLoop rescue and unrescued counts. Investigate
any unrescued points before using the results. Compare precision as
well as elapsed time, and check stability across independent grids.
