# HEPCAT

High Energy Physics Constructive Amplitude Tool

HEPCAT constructs, simplifies and checks scattering amplitudes in C++ and
Wolfram Language. It also exports numerical SPINAS processes and compares
them with independent CalcHEP and MadGraph calculations.

## Run a C++ calculation

From the checkout root, with CMake, a C++17 compiler and GMP installed, run

```sh
b=tests/results/sm-five-build
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release
cmake --build "$b" --target hepcat-sm-five-point --parallel 2
"$b/hepcat-sm-five-point" --family eebarZZh --method ordered --native-only --seed 52731
```

This constructs the tree amplitude for $e^- e^+ \to Z Z h$ from lower-point
amplitudes, then checks the residues and compares the signed amplitude with
an independent Feynman calculation. The program prints the output directory
for the formulas and validation reports. Omit `--method ordered` to use
sewing, or replace it with `--retrieve` to validate the formula stored in
model 2. See the [five-point example](tests/SM-5-point/README.md#construct-and-validate-in-c)
for external comparisons.

To construct one-loop SM amplitudes, build the `hepcat-loop` target.
For example, run `"$b/hepcat-loop" models h A A --format latex` or call
`hepcat::construct_one_loop({"h","A","A"}, sm)` with elementary model 1.
For the symbolic and SPINAS exports and the available integrations, see the [SM catalog](Documentation/Source/SM-one-loop-catalog.md)
or the [QED guide](Documentation/Source/QED-one-loop.md). The
[native C++ guide](csource/README.md) describes the library interfaces.

## Load the package

With the Wolfram working directory set to the HEPCAT checkout root, evaluate:

```wolfram
Get[FileNameJoin[{"source", "HEPCAT.wl"}]]
```

Search Mathematica Help for **HEPCAT** for the package guide, public function
reference pages and examples. `PacletInfo.wl` describes the Help package.

## Directory guide

| Directory | Contents |
| --- | --- |
| `csource/` | Native C++ library and command-line tools for tree and one-loop calculations. |
| `source/` | Loader, spinor algebra and model/construction implementation. Additional modules, numerical adapters and exact-proof helpers are grouped under `internal/`. |
| `models/` | SM elementary model 1 and factorization model 2, elementary QED model 3, and QED factorization models 4 and 5 with physical and spurious pole representations. |
| `Documentation/` | Native Mathematica Help, its reviewed source and build instructions. |
| `examples/` | Worked QED examples for Mathematica and C++, including SPINAS and external validation. |
| `tests/` | Full QED catalog runner and calculation notebook, and SM four- and five-point construction notebooks. The SM five-point inventory and resumable workflow are in `SM-5-point/`. |
| `tests/checks/` | Automated function and integration tests, with known expressions and model variants under `fixtures/`. |
| `tests/benchmarks/` | Timing studies, general-formula tests and comparisons with published expressions. |
| `tests/reference-models/` | Matched CalcHEP and MadGraph Feynman-rule models used for independent validation. |
| `examples/results/` | Local builds and numerical exports for the worked examples. |
| `tests/results/` | Local output from regression tests and catalog runs. |
| `tests/history/` | Earlier notebooks and manual calculations retained for development. |
| `tests/development/` | Detailed development notes, migration records and preserved earlier inputs. |

The local `papers/` directory holds development references. It is excluded by
Git. Experimental models 5 and 6 are retained in
`tests/checks/fixtures/models/` for development and regression tests.

SM model 1 supplies the elementary interactions. Model 2 contains 71 cubic
rows and the complete nonzero amplitudes through six points. There are 357
four-point, 1,418 five-point and 5,235 six-point representatives. Keep
`amps2.mdl` and its four `amps2.6.*.mdl` parts together. Loading model 2
reads the parts automatically. For a five-point calculation in Mathematica,
`ReadModel[modelDirectory, 2, "MaximumMultiplicity" -> 5]` avoids loading
the larger six-point expressions.

The complete four-point amplitudes include the elementary quartic terms.
For native [sewing](Documentation/Source/Cubic-sewing.md), the SM needs
the 71 cubic rows and one independent four-point input, the four-Higgs
interaction. The other complete amplitudes remain available for residue checks.
A missing amplitude returns zero.
See the [SM catalog checks](tests/checks/README.md#sm-factorization-catalog)
and the [100-family seven-point sample](tests/SM-7-point/README.md).
The sample stays outside the model.

## Try a QED amplitude

The [worked QED examples](examples/README.md) show construction, catalog lookup,
output for papers, and export with CalcHEP and MadGraph validation.

## Run the automated checks

From this directory:

```sh
python3 tests/checks/run-wolfram-tests.py --timeout 900
python3 -m unittest discover -s tests/checks -p 'test_*.py' -v
```

The first command runs the standard suites in independent Wolfram kernels.
The timeout applies separately to each suite. Use `--kernel /path/to/WolframKernel`
when the executable is elsewhere. Additional full constructions and external
program integrations are selected explicitly with `--suite`; see the
[check guide](tests/checks/README.md). The Python tests exercise the support
runners and adapters.

The source-pinned [SM five-point regression audit](tests/SM-5-point/README.md#regression-audit)
records the full standard sweep, verified historical-test migrations and the
remaining bounded-search failures, with links to its local logs and summary.

For numerical timing and formula comparisons, start with the
[benchmark guide](tests/benchmarks/README.md). External integrations use the
reader's SPINAS, CalcHEP and MadGraph installations and explicitly selected
models. Each reference model's README records its inputs and conventions.

The benchmark guide also gives the notebook steps and terminal commands for
reproducing the paper figures and rerunning the timing studies. The
[evidence replay guide](tests/benchmarks/reproduction/README.md) explains how
to recompute the precision statistics, check the saved validation reports and
regenerate the amplitude catalog from the included inputs. Saved-data checks
work without the external numerical programs. Fresh physics calculations use
the two construction notebooks and the reader's selected installations.

For AI-assisted derivations or code changes, have your AI read
[AGENTS.md](AGENTS.md). Documentation build instructions are in
[Documentation/README.md](Documentation/README.md).

## License

Copyright (C) 2026 Neil Christensen.

HEPCAT is distributed under the GNU General Public License, version 3 or
any later version. The full text in [LICENSE](LICENSE) is copied from
[GNU's official GPL v3 text](https://www.gnu.org/licenses/gpl-3.0.txt).
The source notices use the template in
[GNU's licensing instructions](https://www.gnu.org/licenses/gpl-howto.html).
Imported reference models retain their upstream notices and terms.
