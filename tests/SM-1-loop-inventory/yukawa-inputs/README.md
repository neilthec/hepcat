# Independent check of running Yukawa inputs

[crundec.tsv](crundec.tsv) gives the six running masses in GeV for the
Yukawa vertices and the coupling used in the evolution. We computed it
with [CRunDec](https://arxiv.org/abs/1703.03751) through the
[rundec 0.7 Python bindings](https://pypi.org/project/rundec/0.7/).
The calculation reads [model 1](../../../models/vars1.mdl) directly.
The script is an optional validation tool. Neither HEPCAT nor the
exported matrix elements need Python bindings for mass evolution.

## Reproduce the check

Run from the HEPCAT root in an environment with Python 3.11. The following
commands install the optional package in a scratch directory.

```sh
d=tests/SM-1-loop-inventory/yukawa-inputs
pkg=tests/results/crundec-sm-mass
python3.11 -m pip install --target "$pkg" rundec==0.7
PYTHONPATH="$pkg" python3.11 -B "$d/reference.py" --check "$d/crundec.tsv"
```

Omit `--check` to print a fresh table. To compare a numerical calculation
with CRunDec, supply a TSV in the same column and scale order. The
relative tolerance is 5 × 10⁻⁹ to allow for numerical evolution in
`AlphasExact`. The one-loop analytic solution and CRunDec agree within
1.4 × 10⁻⁹ in this test. These numbers measure agreement of algorithms
at a fixed perturbative order. They are unrelated to the uncertainties
of the input masses or higher orders.

## Model and scales

* Use five active quarks at MZ = MW / √(1 − SW²) with
  αs(MZ) = GG² / (4π) = 0.09928793589569. This matches the model
  coupling used for the amplitude. The separate model entry
  `alphaSMZ` has a different value.
* Use `Mu`, `Md` and `Ms` as four-flavor MS-bar inputs at 2 GeV.
  The 2 GeV convention for `Ms` is an explicit benchmark choice.
  Use `McMc` = 1.23 GeV and `MbMb` = 4.25 GeV at their own scales.
  The scale conventions follow the
  [PDG quark summary](https://pdg.lbl.gov/2026/tables/rpp2026-sum-quarks.pdf).
  All central values come from model 1. In particular its strange, charm
  and bottom inputs differ from the PDG central values.
* Evolve at one loop with four active quarks through the bottom threshold,
  five through the top threshold and six above. Keep the coupling and
  lighter masses continuous at the two thresholds. Use `mOS2mMS` to
  convert the model top pole mass at 172.5 GeV before six-flavor running.
  The evolution never goes below 1.23 GeV and never uses the light-quark
  masses themselves as renormalization scales.

This checks the QCD inputs to the Yukawa coupling. It does not test
the finite counterterm, the spinor contractions or the real radiation.
External and internal kinematic masses stay at their original model values.
