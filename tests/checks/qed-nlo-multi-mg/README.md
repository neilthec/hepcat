# Independent QED reference weights from MadGraph5_aMC@NLO

These tests generate MadLoop and tree matrix elements with MG5_aMC 3.8.1,
CutTools, GNU Fortran and a C compiler. They use the one-flavor on-shell
QED model made by `../qed-nlo-native/qedmodel.py` from MG's loop model.
No HEPCAT amplitudes or stored numbers enter the generated weights.

## Run from the repository root

Choose a fresh working directory on a filesystem with a short path free of
spaces. Use a clean MG installation. The generator copies it to scratch.

```sh
tools=$PWD/tests/checks/qed-nlo-multi-mg
mkdir -p tests/results/nlo-multi-mg
cd tests/results/nlo-multi-mg
python3 -B "$tools/setup.py" /path/to/MG5_aMC
python3 -B "$tools/build.py"
python3 -B "$tools/verify.py"
```

Python 3.9 or later is required. For a quick check, give `build.py` and
`verify.py` the same channel name, for example `eEaaa`. The default builds
all charged reactions and the leading six-photon rate. Five photons vanish
by charge conjugation. The six-photon amplitude has no Born contribution.
MadLoop automatically changes `[virt=QED]` to `[sqrvirt=QED]` for this case.
The script escapes a minus sign in MG 3.8.1's generated electron counterterm
identifier before rebuilding the model. An initial MG compilation warning
about the compiler version can accompany this identifier issue. The separate
build must succeed.

For a cluster with Slurm, submit `init.slurm` in an empty output directory
with `TOOLS` and `MG5` exported as absolute paths after loading the compilers
and Python. The script creates `reference/lib/` and a separate copy for
higher-precision replay in `reference/libqp/`.
On either system, to build optional independent replay directories manually:

```sh
python3 -B "$tools/precision.py" libqp --mode 4
python3 -B "$tools/precision.py" libauto --mode -1
python3 -B "$tools/verify.py" --directory libqp eeeeaa
```

Mode -1 uses MadLoop's stability test and automatic precision rescue.
Mode 4 requests quadruple precision, with double-precision external momenta
and output. These are the defaults for the charged and six-photon channels,
respectively. Mode 1 is unchecked double precision. Large cancellations in
the six-photon amplitude below pair threshold can render mode 1 inaccurate.
The complete six-photon check in mode 4 can take many minutes.
To also test the six-photon helicity normalization, add
`--check-helicities aaaaaa`. Change its center-of-mass energy with
`--photon-energy`. Charged checks compare separately generated Born terms,
the signed soft pole and double pole, and the soft limit of a separately
generated tree amplitude with one additional photon. They print the raw
relative errors, including those for small poles.

## Matrix-element interface

The process label uses `e`, `E` and `a` for electron, positron and photon in
physical order, two incoming then the final particles. Replace `e` with `m`
and `E` with `p` in the library filename. Keep the sibling resource directory,
for example `lib/mpaaa.so` and `lib/mpaaa/`. Load each library locally using
`dlopen` in its own worker process. Call `mg_init` once before timing.
The Fortran routines have global state. Initialization temporarily changes
the current working directory. Avoid concurrent calls in the same process.

```c
int mg_init(void);
int mg_virtual(const double *p, double *w);
int mg_born(const double *p, double *w);
int mg_real(const double *p, double *w);
int mg_fixed(const double *p, int h, double *w);
int mg_hel(const double *p, int h, double *w);
int mg_status(void);
```

All except `mg_status` return zero on success. A nonzero result must be
investigated or replayed. `mg_status` returns the last MadLoop status.
A code in the 400s indicates unsuccessful stability rescue. A code in
the 100s reports no automatic stability test. Use units with
`m = mu_R = 1`, `1/alpha = 137.035999084` and momenta packed as
`E,px,py,pz` per particle. Use positive energies for both beams and finals.
The real-emission photon is appended last.

The weights sum final spins and average incoming spins. They contain no
final-state symmetry factors, flux, phase space or subtraction. For charged
processes, `mg_virtual` returns four doubles in order, the Born square, the
finite interference, its single and double poles. `mg_born` and `mg_real`
return a single tree-level squared matrix element each. These functions
allow a common integration driver to compare different matrix elements.
Such a run measures MG standalone amplitudes under that driver's integration
and subtraction choices. It does not measure a native MadEvent or FKS run.

For any available channel, `mg_fixed` returns the same four entries at
one physical helicity without the initial average. For `N` particles,
bit `N-1` of `h` refers to the first beam and bit zero to the last particle.
A set bit means positive helicity on either side of the reaction. The
interface reads the generator's helicity ordering from the resource file.
To recover the spin average, sum these weights and divide by four.
Use `mg_hel` instead for uniform helicity sampling. It multiplies each
fixed weight by `2^N/4`.

For six photons, `mg_virtual` returns the leading loop square in `w[1]`.
The other entries are zero up to numerical errors. `mg_hel` returns the
corresponding four entries for one uniformly sampled helicity `h` in 0..63.
A set bit selects positive helicity, with bit 5 for beam one and bit 0 for
the last photon. It already includes the sampling weight 64/4. Averaging
`w[1]` over `h` gives the complete spin average. The charged tree routines
are unavailable for this process.


## Integrate the independent matrix elements as a diagnostic

This optional library uses the HEPCAT cuts and infrared subtraction. Use
the separate [MadFKS adapter](../qed-nlo-native/README.md) for an independent
test of the integrated subtraction. In a build with HEPCAT_QED_NLO and
BUILD_TESTING enabled, run from the repository root, for example on Linux,

```sh
cmake --build "$build" --target hepcat_qed_nlo_reference
HEPCAT_NLO_MG_RESCUE="$reference/libqp/mpaaa.so" \
python3 csource/qed_nlo/calchep/run.py --calchep "$CALCHEP" \
  --library "$build/libhepcat_qed_nlo_reference.so" \
  --matrix-library "$reference/lib/{code}.so" --process eEaaa \
  --terms 4 5 2 --calls '1x1 64x3' --output tests/results/mg-tree-loop
```

Use a fresh directory per invocation. Set the rescue channel explicitly
when requesting a higher precision replay on a failed pole test. For
six photons, specify only term 5 and set HEPCAT_NLO_MG_SPINS to an
independent integer seed to sample one helicity uniformly at each point.
With this variable unset the provider performs the full spin sum. Keep
the quadruple-precision library for this low-energy calculation.

## Seven external particles

The seven-point checks are opt-in. They cover ten charged reactions with
a seven-leg Born square, a renormalized virtual interference and an
eight-leg real-emission tree. The separate seven-photon amplitude vanishes
by charge conjugation. Measure the absolute residual of the loop square
for this process, where no relative comparison with the Born is possible.

Start in a fresh scratch directory. The following is a Bash example. On a
cluster the builds may run separately in independent empty directories.
Merge their disjoint library folders only once their builds succeed.

```sh
channels=(eEaaaaa eaeaaaa aaeEaaa eeeeaaa eEeEaaa eaeeEaa aaeeEEa eEeeEEa eeeeeEa eaeeeEE)
python3 -B "$tools/setup.py" /path/to/MG5_aMC "${channels[@]}" aaaaaaa
python3 -B "$tools/build.py" "${channels[@]}" aaaaaaa
python3 -B "$tools/precision.py" libqp --mode 4
python3 -B "$tools/precision.py" libdp --mode 1

mkdir raw fix
for p in "${channels[@]}"; do
    name=$(printf %s "$p" | tr eE mp)
    python3 -B "$tools/seven_scan.py" "$p" "raw/$name.csv"
    python3 -B "$tools/seven_scan.py" "$p" "fix/$name.csv" \
        --directory libdp --helicities {0..127}
done
python3 -B "$tools/seven_scan.py" aaaaaaa raw/odd.csv --count 1 \
    --directory libqp --helicities 0 1 3 7 21 42 63 127
```

Each scan writes a new file and records the CPU seconds, generated tree,
soft-limit error, raw pole coefficients, signed expected pole, MadLoop status
and return code. The `check` column screens poles against each individual
state's scale. The final comparison uses the spin-averaged Born as a common
scale to handle small helicity components. Run `points.py` for the identical
seven-leg momenta, and `points.py --real` for the independent eight-leg
kinematics. Seeds 1001 to 1005 are interior tests without cuts. The
`accepted` flag records the angular selection for charged final particles in
multipair reactions. To generate only accepted points pass `--accepted-only`
to both scan and point generators. Increase `--count` on each for larger
studies. Only the first seed is used in the odd-photon check.

Compile `fixed.cpp` as directed in its header. Use absolute paths for the
executable `$fixed` and model folder `$models`. The independent HEPCAT output
contains six fields per row, process, seed, state, Born, finite and single
pole. State -1 is the helicity sum divided by four, -2 the real tree in the
Born column and -3 the orthonormal spin sum.

```sh
python3 -B "$tools/points.py" | "$fixed" "$models" virtual > points-hc.csv
python3 -B "$tools/points.py" --real | "$fixed" "$models" real > real-hc.csv
python3 -B "$tools/audit_seven.py" --madloop raw/*.csv fix/*.csv \
    --hepcat points-hc.csv real-hc.csv --output first
```

The audit exits nonzero for missing records or flagged comparisons.
Inspect `sum.csv`, `fixed.csv`, `grid.csv`, `odd.csv` and `missing.csv`. The
`grid.csv` report combines the 128 independent fixed-helicity weights
and divides by four before comparing to the HEPCAT spin average. The
`recheck.csv` report lists double-precision records to retry. Replay affected
points at higher precision using a fresh output path for every run, e.g.

```sh
python3 -B "$tools/seven_scan.py" eeeeaaa replay-h.csv --start 1002 \
    --count 1 --directory libqp --helicities 0 1 126
python3 -B "$tools/seven_scan.py" eeeeaaa replay-sum.csv --start 1002 \
    --count 1 --directory libqp
python3 -B "$tools/audit_seven.py" --madloop raw/*.csv fix/*.csv replay-*.csv \
    --hepcat points-hc.csv real-hc.csv --output checked
```

A successful higher precision MadLoop value takes priority independently of
agreement. The report retains the number of attempts and statuses, the
selected source and the CPU time of every attempt combined. Keep the raw
files as well. For HEPCAT precision replays, append the new CSV files after
the baseline files in `--hepcat`. Only matching records are replaced.

After a complete first round of replays, repeat the audit. A grid can still
accumulate a finite error larger than 1e-6 of the spin-averaged Born despite
passing the separate helicity checks. On those grids, the new `recheck.csv`
requests every remaining double-precision helicity with absolute finite
error larger than 1e-7 of the spin-averaged Born, regardless of sign.
Finish that entire list before checking the sum again. Review any
unresolved extended-precision discrepancies manually.

The common error scale is the spin-averaged Born at the point. The audit
flags Born errors above 1e-8, finite errors above 1e-6 for a direct sum
or 1e-5 for a single helicity, single-pole errors above 1e-7 and double
poles above 1e-8. It checks the separately generated real tree to 1e-8
relative to that tree. The soft limit uses a relative tolerance of 1e-4
at photon energy 1e-7 in electron mass units. The raw seven-photon
square is compared to an absolute tolerance of 1e-22.
