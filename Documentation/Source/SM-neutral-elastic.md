# Elastic ZZ scattering and double Higgs production

These are the virtual electroweak amplitudes for ZZ to ZZ or hh with
the masses and couplings of model 1. For example, from the repository
root with the SM pair integrals and SPINAS enabled, run

```sh
b=tests/results/build
d=tests/results/ZZ
"$b/hepcat-loop-formulas" models sm neutralelastic.ZZhh.LLhh.loop latex
"$b/hepcat-loop-formulas" models sm neutralelastic.ZZZZ.xyLt.insertion mathematica
"$b/hepcat-sm-loop" models neutral-elastic --spinas "$d"
cmake -S "$d" -B "$d/build" -DHEPCAT_BUILD="$PWD/$b" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$d/build" --parallel 2
"$d/build/pair-run" models ZZhh 500 -0.4
```

The first two letters of the spin string refer to the incident Z's.
Choose x, y or L along the beams, t, y or L for the outgoing Z's,
and h for a scalar. The generated client accepts twice the spin
projection for each particle. For a rate use the real part of the
complex interference. The averages sum outgoing spins, divide by nine
and include no flux, phase space or identical-particle divisor.

Use `born`, `cycle`, `joined`, `insertion`, `local` or `loop` for the
tree, four-end cycle, corrected three-end products, two-point
insertions, local terms or the sum of the four virtual parts. The
`expanded` option expresses the proper cycle in individual moments.
The ordinary expression retains the exact spin integrals. For each
partition HEPCAT takes the real mass shift at the pole once. The
longitudinal and transverse parts have the same mass subtraction.
Only external ends carry a residue. The scalar interaction shift
includes the tadpole in the same prescription as the Higgs pole.

Run `ctest --test-dir "$b" -R '^sm_neutral_elastic' --output-on-failure`.
[Signed spin tests](../../tests/checks/neutral-elastic-reference/) and
[MadLoop interferences](../../tests/checks/neutral-elastic-madloop/)
cover 270 spins and six averages at 300, 500 and 800 GeV. These checks
use all model masses, diagonal flavor mixing, zero widths and the
on-shell electric charge. No validation files enter the amplitudes.
