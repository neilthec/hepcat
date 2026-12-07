# QED amplitude examples

The [C++ example](QED-9-point-construction.cpp) and the
[Mathematica notebook](QED-9-point-construction.nb) work through the same
processes. Both construct electron-positron scattering. The C++ example
constructs the three-photon helicity amplitudes. The notebook constructs
the mixed two-photon amplitude and uses the catalog for the three-photon
export. Both exports cover all eight three-photon helicity assignments.
The last example looks up the amplitude with seven positive-helicity photons.
The nine-point formula is large. The examples show how to print it or save
it on request.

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
From inside `examples/`, use these commands to launch them.

```sh
(cd results/qed-example/cpp/eeAAA/build/results && ./n_calchep)
(cd results/qed-example/cpp/eeAAA/build/PROC_eeAAA && ./bin/madevent)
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

The C++ example starts both integrations with pointlike 500 GeV beams and
the same photon acceptance. Each photon must have transverse momentum of at
least 10 GeV and absolute pseudorapidity at most 2.5. Every photon pair must
have `Delta R` of at least 0.4. In CalcHEP, `a` aliases the photon `A`, and
`T(a)`, `N(a)`, and `J(a,a)` implement the three cuts. In MadEvent the
corresponding run-card entries are `pta`, `etaa`, and `draa`. CalcHEP also
provides `j` for gluons and the four lightest quark flavors, plus `l` for
charged leptons, including antiparticles present in the model. Only aliases
with members in the model are created. The QED model therefore supplies `l`
for electrons and positrons. The example applies cuts to photons.

For this tree-level process the acceptance removes the soft and beam-collinear
regions. CalcHEP uses its default three-body phase-space map and the regularization
table is empty. The same model inputs, two pointlike beams, and the same
acceptance define the cross section. Results fluctuate within Monte Carlo
integration errors. Compare the cross sections in pb and use the reported
integration errors when judging agreement.

Edit `backends.photon_cuts` in the C++ example to change the shared settings
for a new run. CalcHEP loads `calchep-session-defaults.dat` into the `results`
folder of a fresh build and preserves saved sessions. To use a new preset with
an existing export, configure and build into a new directory. MadEvent retains
edits when the export settings are unchanged and archives the previous session
when those settings change. Check the cuts in both programs if you edit a card
or session.

From the generated `eeAAA` directory, run the two integrations as follows.

```sh
# CalcHEP batch integration. The interactive equivalent is ./n_calchep.
(cd build/results && /path/to/CalcHEP/bin/run_vegas)

# At the MadEvent prompt, type: launch matched -f
(cd build/PROC_eeAAA && ./bin/madevent)
```

The full [C++ catalog runner](../tests/QED-catalog-runner.cpp) and
[Mathematica calculation notebook](../tests/QED-6-point-construction.nb) live in
`tests/`. See the repository README for running the full checks.
