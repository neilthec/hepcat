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
model bundled with HEPCAT. If MadGraph uses a different Python from your
shell, set `madgraph_python` in C++ to the interpreter used by `bin/mg5_aMC`.

The examples select `readable` in C++ and `"Readable"` in Mathematica so you
can follow the generated helicity formulas. Select `optimized` or
`"Optimized"` to share more computations across the spin sum. CalcHEP compares
the full polarization sum. MadGraph compares individual helicity assignments
and the complete sum.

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

The full [C++ catalog runner](../tests/QED-catalog-runner.cpp) and
[Mathematica calculation notebook](../tests/QED-6-point-construction.nb) live in
`tests/`. See the repository README for running the full checks.
