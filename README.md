# HEPCAT

High Energy Physics Constructive Amplitude Tool

HEPCAT constructs tree amplitudes from elementary on-shell amplitudes and
lower-point factorization channels. It simplifies the resulting spinor expressions
and checks their residues, high-energy behavior and reference independence.
Feynman diagrams provide an independent check of the completed amplitude.

## Reproduce an amplitude

| Calculation | Mathematica | C++ |
| --- | --- | --- |
| Single-flavor massive QED | [QED notebook](examples/QED-construction.nb) | [QED program](examples/QED-construction.cpp) |
| Four-point Standard Model | [SM notebook](tests/SM-4-point-construction.nb) | [SM program](tests/SM-4-point-construction.cpp) |

In Mathematica, open a notebook, evaluate **Setup**, then evaluate the process
and validation cells you want. Both QED examples show scattering and three-photon export.
The notebook retrieves and validates a seven-point amplitude. The C++ program
also demonstrates nine-point lookup. [QED example instructions](examples/README.md)

To read the exact formula stored in the QED catalog, set the Wolfram working
directory to the repository root and load the package in its own cell.

```wolfram
Get[FileNameJoin[{"source", "HEPCAT.wl"}]]
```

In a new cell, for example, retrieve the five-point amplitude with two positive
and one negative photon helicity.

```wolfram
qedPhysical = ReadModel["models", 4];
RetreiveAmplitude[{"e", "E", "A.+", "A.+", "A.-"}, qedPhysical]
```

Use model 5 for the spurious-pole representation. The C++ spelling is
`model.retrieve_amplitude(particles)`. All external legs are incoming. Lookup
returns zero for an absent entry. Model 3 supplies elementary QED interactions.
For the SM, model 1 supplies the elementary interactions and model 2 stores
the complete nonzero four- and five-point amplitudes used in factorization.
An independent construction can give an algebraically equivalent expression
with a different size. Lookup returns the model's particular representation.

## Build and validate in C++

Use `#include "hepcat.hpp"` and link against `hepcat_reduce` in your own programs.
The header prints a short welcome message on standard error at startup.

With CMake 3.18 or later, a C++17 compiler and GMP with its C++ bindings
installed, open a terminal in [the `examples/` directory](examples/) to build
and run the QED example.

```sh
cmake -S ../csource -B results/build -DCMAKE_BUILD_TYPE=Release
cmake --build results/build --target hepcat-qed-example
results/build/hepcat-qed-example
```

From the repository root, use the test build for the native regression suite
and four-point SM example.

```sh
cmake -S csource -B tests/results/build -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/build --parallel 2
cmake -E chdir tests/results/build ctest -LE integration --output-on-failure
tests/results/build/hepcat-sm-four-point --family sm01_uUCc
```

The SM program also compares the constructed expression with SM model 2.
Use the full [C++ catalog runner](tests/QED-catalog-runner.cpp) to validate a stored
QED family or the entire published catalog. The full Mathematica calculation
series is in the [QED regression notebook](tests/QED-6-point-construction.nb).

```sh
tests/results/build/hepcat-qed --family eeAAA --preference spurious --retrieve
tests/results/build/hepcat-qed --publication --retrieve
```

Omit `--retrieve` to run the constructor. Use `--list` to see the available
families. The full catalog run is substantially more expensive than a single
family. The catalog runner and SM program take `--spinas DIR`, `--calchep DIR` and `--madgraph DIR`
for local installations. The external comparisons also need Python and a Fortran
compiler. The matched [CalcHEP model](models/reference/calchep/README.md)
and [MadGraph models](models/reference/madgraph/README.md) are included.

The notebooks and C++ programs request 100,000 phase-space points for the external comparisons by default.
CalcHEP checks the polarization sum. MadGraph checks the exported helicities
and their sum. For a QED run restricted to a single helicity, the external
comparison uses polarized MadGraph. Specify `--seed N` to repeat a run.
The runners print their result directory under `tests/results/spinas-output/`.
The worked QED examples write under `examples/results/qed-example/`.

The notebooks expose the installation paths and the sample count in **Setup**.

## Further reading

Search for **HEPCAT** in Mathematica Help, or open the
[package guide](Documentation/English/Guides/HEPCAT.nb).
The [C++ guide](csource/README.md) covers construction, identity edits and
output formats. [AGENTS.md](AGENTS.md) describes how to work through a
derivation with the package. The development revision contains the
[paper benchmarks and figure reproduction instructions](https://github.com/neilthec/hepcat/tree/3d6ef3e85434cc57f231a70abf617f3ae357765d/tests/benchmarks)
and the [separate equal-helicity formula and precision study](https://github.com/neilthec/hepcat/tree/3d6ef3e85434cc57f231a70abf617f3ae357765d/tests/benchmarks/publication-qed/all-positive.md).

The [archived paper validation records and replay instructions](https://github.com/neilthec/hepcat/blob/aa676a9c198f9b50a682adc2bc98be590b4adb0e/tests/benchmarks/reproduction/README.md) are available with the earlier publication revision.

## License

Copyright (C) 2026 Neil Christensen.

HEPCAT is distributed under the GNU General Public License, version 3 or
any later version. The full text in [LICENSE](LICENSE) is copied from
[GNU's official GPL v3 text](https://www.gnu.org/licenses/gpl-3.0.txt).
The source notices use the template in
[GNU's licensing instructions](https://www.gnu.org/licenses/gpl-howto.html).
Imported reference models retain their upstream notices and terms.
