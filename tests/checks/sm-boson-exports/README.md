# Check all 132 one-loop pair exports

This optional test uses the public SM exporter, a licensed Wolfram kernel
and pdfLaTeX with `amsmath` and `amssymb`. Use Python 3.9 or newer.
Start in the repository root. A symbolic build suffices.

```sh
build=tests/results/sm-symbolic
cmake -S csource -B "$build" -DCMAKE_BUILD_TYPE=Release -DHEPCAT_SM_PAIR=OFF
cmake --build "$build" --target hepcat-sm-loop --parallel 1
python3 tests/checks/sm-boson-exports/run.py --build "$build" --examples \
    > tests/results/three-pair-exports.tsv
python3 tests/checks/sm-boson-exports/run.py --build "$build" \
    > tests/results/all-pair-exports.tsv
```

Set `--wolfram-kernel` and `--pdflatex` to the executable paths if the
commands are missing from your search path. For a multi-configuration
build, pass the directory that contains `hepcat-sm-loop` to `--build`.
Use `--keep tests/results/pair-examples` to save the three example
projects in a new directory. The test generates each project afresh,
one at a time, and deletes its working copy. The full run can take
several minutes. Each output table row records a successful check.
A nonzero exit status or a partial table means the test did not finish.

The full run includes 54 [neutral and 48 charged electroweak
families](../../../Documentation/Source/SM-boson-pair.md) and
30 [gluon families](../../../Documentation/Source/SM-gluon-quark.md).
The neutral bosons with neutrino daughters use a
[separate client](../../../Documentation/Source/SM-neutrino-boson.md).

* The 132 choices give 2,427 physical spin assignments. The linear basis
  tables include an additional 297 vanishing neutrino slots. The test
  checks all selectors and the phase of each linear polarization.
* Six two-gluon families have three color coefficients each. This gives
  144 tree, 144 electroweak and 144 QCD formulas in **each** format.
  The lepton QCD terms are explicit zeros. The kernel reads each
  Wolfram formula under `HoldComplete` and checks the four ordered mass
  rules. pdfLaTeX typesets the math of each alignment row in a separate
  box, without placing the entire expression on one page.
* For `W+A ne`, `Zh t` and `GG t`, the kernel evaluates the exported
  trees with `ModelParameterRules` for model 1. It compares the
  signed complex coefficients from the linear spin table with 216
  independent Feynman values, including all three gluon colors.
  The center-of-mass energies are 300, 500 and 800 GeV, with 400
  replacing 300 for top pairs. The corresponding cosines are 0.3,
  -0.4 and 0.27. The absolute tolerance is \(10^{-12}\).
  The `--examples` option runs just these three families, including
  syntax checks for all 15 formula pairs.

The syntax checks do not evaluate tensor integrals. The numerical
SPINAS comparisons against signed Feynman amplitudes and MadLoop
require a separate build with `HEPCAT_SM_PAIR=ON`, the tensor integral
backend, SPINAS and CTest. See the two client guides above. Run

```sh
ctest --test-dir "$pair_build" --output-on-failure \
    -R '^sm_(boson_pair_spinas_(neutral|weak)|gluon_quark_spinas)$'
```

Here `pair_build` specifies the numerical build directory.
