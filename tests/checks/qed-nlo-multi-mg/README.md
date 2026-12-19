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
