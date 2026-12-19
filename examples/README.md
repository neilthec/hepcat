# QED amplitude examples

The [C++ example](QED-construction.cpp) and the
[Mathematica notebook](QED-construction.nb) both construct
electron-positron scattering and export all eight three-photon helicity
assignments. The C++ example constructs the three-photon amplitudes. The
notebook constructs the mixed two-photon amplitude and uses the catalog
for the three-photon export.

Both examples finish by retrieving and validating the seven-point amplitude
for an electron, a positron, and five positive-helicity photons. To skip this
final validation, set `validateSevenPoint = False` in the notebook's Setup or
`validate_seven_point = false` in the C++ example.

## Run an example

In Mathematica, open the notebook, evaluate **Setup**, and work down the
notebook. For C++, open a terminal in this `examples/` directory and run the following commands.

```sh
cmake -S ../csource -B results/build -DCMAKE_BUILD_TYPE=Release
cmake --build results/build --target hepcat-qed-example
results/build/hepcat-qed-example
```

Set `retrieve = true` in C++ to look up and recheck the three-photon amplitudes.
Set `useStoredAmplitudes = False` in Mathematica to construct the mixed
three-photon amplitude. That calculation can take several minutes.
Model 4 gives physical-pole expressions. Model 5 favors spurious poles. The
mixed-helicity expression is displayed and saved as a LaTeX math fragment.
In C++ use `plain_text()`, `latex()` or `mathematica()` to choose a form.
In Mathematica evaluate the expression to display it, or use `TeX[expression]`
to make a LaTeX fragment.

## Generated SPINAS projects

The setup settings specify the SPINAS checkout, CalcHEP installation and
MadGraph installation. Point them to your own directories. Leave either
optional backend path empty in C++, or set it to `None` in Mathematica,
to skip that backend. The amplitude checks still use an independent Feynman
model bundled with HEPCAT. The notebook constructs and retrieves its amplitudes
without Python. Its MadGraph comparison accepts Python 3.9 or later. Use a
version that your MadGraph installation also accepts. If MadGraph uses a
different Python from your shell, set `madgraph_python` in C++ to the
interpreter used by `bin/mg5_aMC`.

The examples select `readable` in C++ and `"Readable"` in Mathematica.
In the Mathematica export, open `results/qed-example/wolfram/eeAAA/process.cpp`
and find `eeAAA::amp`. The eight photon helicity assignments have direct
formulas using native SPINAS products such as `a12a.v(ds1, ds2)` and named
propagator denominators such as `t13`. The C++ export under
`results/qed-example/cpp/eeAAA/` follows the same conventions.

Select `optimized` or `"Optimized"` to share more computations across the spin
sum. CalcHEP compares the full polarization sum. MadGraph compares individual
helicity assignments and the complete sum.

Each example prints its project path under `examples/results/qed-example/`.
Open `process.cpp` there to see the amplitudes and `calchep-spinas.cpp` or
`madevent-spinas.cpp` to see the enabled numerical adapters. After validation,
the C++ example prepares the enabled numerical programs and prints their paths.
From inside `examples/`, these commands open the Monte Carlo programs generated
by the Mathematica notebook. For the C++ example, replace `wolfram` with `cpp`.

```sh
(cd results/qed-example/wolfram/eeAAA/build/results && ./n_calchep)
(cd results/qed-example/wolfram/eeAAA/build/PROC_eeAAA && ./bin/madevent)
```

CalcHEP needs its numerical libraries, including `lib/n_calchep.o`. The example
prints a build log path if it cannot prepare an enabled program. To build the
standalone SPINAS executable or rebuild a project yourself, run these commands
from the generated project directory.

```sh
cmake -S . -B build
cmake --build build
```

The generated build also contains the validators for the enabled backends.

### Compare integrated cross sections

Both examples use pointlike 500 GeV beams. Each photon must have transverse
momentum of at least 10 GeV and absolute rapidity at most 2.5. Every photon
pair must have `Delta R` of at least 0.4. The **Cuts** menu in `n_calchep`
shows `T(a)`, `Y(a)` and `J(a,a)`. The corresponding MadEvent run-card entries
are `pta`, `etaa` and `draa`.

CalcHEP's **Composites** menu defines `a` for photons, `l` for charged leptons
and `j` for gluons and the four lightest quark flavors, including antiparticles
present in the model. The QED model has `a` for `A` and `l` for `e` and `E`.
The event adapters currently support colorless tree-level matrix elements.

Each separation cut covers every matching pair of distinct outgoing particles.
For example, in `e,E -> e,E,A,A` the three cut rows cover all six pairs.

| CalcHEP | MadEvent | Pairs tested |
| --- | --- | --- |
| `J(a,a)` | `draa` | One photon pair |
| `Udr(a,l)` | `dral` | All four photon and lepton combinations |
| `Udr(l,l)` | `drll` | The electron and positron |

For massless pairs CalcHEP's `J` uses pseudorapidity, which equals rapidity.
When a group includes a massive final particle, HEPCAT supplies `Udr` to
compute the smallest separation in rapidity and azimuth over the matching
pairs. A lower bound on that minimum applies to every pair. `Udr` reads the
current **Composites** definitions, so changing a group's members changes
which pairs are tested. If no pair matches, the lower bound leaves the event
untouched. Edits in CalcHEP do not update the MadEvent card.

For this tree-level process the acceptance removes the soft and beam-collinear
regions. CalcHEP uses its default three-body phase-space map and the regularization
table is empty. The same model inputs, two pointlike beams, and the same
acceptance define the cross section. Results fluctuate within Monte Carlo
integration errors. Compare the cross sections in pb and use the reported
integration errors when judging agreement.

Both exporters also set cuts for other final states. Charged leptons have the same thresholds as photons. Jets have
a 20 GeV transverse momentum threshold and a rapidity range of −5 to 5.
The minimum separation is 0.4 for every applicable pair, measured in rapidity
and azimuth. Rapidities use the particle energies, including for massive legs.
HEPCAT raises its default beam energy above 500 GeV when needed to open
the process. In Mathematica, set `"IntegrationCuts" -> <|"BeamEnergy" -> 250|>`
for 250 GeV per beam. In C++, use `backends.integration_cuts["BeamEnergy"] = 250;`.
Other cuts keep their default values. The same options accept MadEvent run-card
keys such as `pta` for the minimum photon transverse momentum. Use
`"IntegrationCuts" -> None` or `backends.matched_integration_cuts = false;` to
leave the integration settings to the external programs.

The Mathematica example uses `"Overwrite" -> True`. When either exporter first
applies the preset to an existing CalcHEP build, or when its settings change,
the previous run is saved in `build/results.previous` (or a numbered copy).
Rebuilding with the same settings preserves edits made in CalcHEP.
MadEvent uses the cuts in `Cards/run_card.dat`. The point-by-point amplitude
checks use their own phase-space samples.

For three or more outgoing particles and multiple phase-space mappings,
new HEPCAT sessions use MadEvent's propagator weights (`sde_strategy = 2`)
when the installed templates support them. These weights guide sampling.
Each mapping evaluates the full HEPCAT amplitude. Older templates divide
the integral equally among mappings.

For two outgoing particles, the CalcHEP session requests 24 production
iterations of 100,000 calls each. With only one scattering angle, a hard
acceptance boundary can fall within a single VEGAS cell. Repeating the
integration improves the error estimate for that cell. When four or more
outgoing particles occupy several acceptance groups, such as leptons and
photons, VEGAS first adapts the grid for ten iterations of 20,000 calls,
then runs six production iterations of 100,000 calls. For five to seven
outgoing particles consisting of photons and charged lepton pairs, the
session instead uses six warmup iterations of 100,000 calls and six
production iterations of 200,000 calls. The kinematical scheme samples the
photons first to help VEGAS resolve soft radiation. The numbered legs in
this scheme specify integration coordinates. The cuts apply to every
member of each alias in any ordering. Other multibody
sessions use three warmup iterations of 20,000 calls and four production
iterations of 150,000 calls.

A successful program exit alone does not establish convergence. Check the
warmup and production iteration counts in CalcHEP's `prt_1`, and check the
reported error in both programs. For processes with several soft or nearly
collinear particles, repeat with a different seed and a larger sample if the
estimates differ by more than the combined integration errors.

From the generated `eeAAA` directory, run the two integrations as follows.

```sh
# CalcHEP batch integration. The interactive equivalent is ./n_calchep.
(cd build/results && /path/to/CalcHEP/bin/run_vegas)

# At the MadEvent prompt, enter: survey matched --accuracy=0.01 --points=5000 -f
(cd build/PROC_eeAAA && ./bin/madevent)
```

The full [C++ catalog runner](../tests/QED-catalog-runner.cpp) and
[Mathematica calculation notebook](../tests/QED-6-point-construction.nb) live in
`tests/`. See the repository README for running the full checks.
