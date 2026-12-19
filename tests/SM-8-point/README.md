# Can sewing work without the seven-point amplitudes?

This sample tests 100 distinct eight-point Standard Model processes.
Construction uses only the 71 cubic interactions and the local `hhhh`
vertex in model 1. HEPCAT saves the result before opening either
reference model. The complete lower
amplitudes through six points enter only the separate residue check.

## How the sample was chosen

A seven-point amplitude can enter an eight-point tree residue only next
to a three-point amplitude. For every external pair and every allowed
cubic interaction, replace the pair by the crossed intermediate particle.
Reject the entire family if **any** resulting seven-particle multiset is
already known. The test ignores photon and gluon helicities, permutations
and crossing. It also excludes charge conjugates and simultaneous generation
changes within the lepton and quark doublets.

The exclusion list starts from the [seven-point sample](../SM-7-point/sample.py),
the additional pair of W bosons with five Higgs bosons, and the seven-point
QED families in models 4 and 5. This gives 637 seven-particle multisets after
relabeling. Of 25,823 eight-point SM families with a tree, 10,319 are excluded.
In particular, eight gluons and eight Higgs bosons would each reuse a known
seven-point family.

The fixed sample covers the remaining 18 sectors and all 30 interacting
species. It includes two, four, six and eight external fermions, neutral and
charged currents, identical particles, Higgs bosons, gluons and photons.
Every selected process has at least one connected partition requiring an
absent seven-point amplitude. This is a coverage test. It does not estimate
the average cost or success rate of the full eight-point catalog.

## Reproduce a calculation

Start in the repository root. Use C++17, GMP, SPINAS and MadGraph with the
same setup as for the [seven-point calculations](../SM-7-point/README.md).
Set `HEPCAT_SPINAS_DIR` and `HEPCAT_MADGRAPH_DIR` if the installations are
outside the standard sibling directories. Use a new output directory.
The larger processes need a compute node with substantial memory.

```sh
work=tests/results/sm-eight
cmake -S tests/SM-8-point -B "$work/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/build" --parallel 4
python3 tests/SM-8-point/sample_check.py
python3 tests/SM-8-point/sample.py --output "$work/plan"
python3 tests/SM-6-point/sewing_seeds.py --models models --output "$work/seeds"
set -- ne Ne ne Ne nm Nm h h
```

Use the legs from a row of `plan/sample.tsv` in the order listed.
All momenta are incoming in the algebra. The numerical comparison crosses
legs 3 through 8. The seed for row number `i` is 8121600 plus `i`.
The following example uses row 49. The executable is built from the
[shared driver](../SM-7-point/construct.cpp) with eight external legs.

```sh
"$work/build/hepcat-sm-eight-point" . "$work/seeds" "$work/run" 100000 8121649 4 "$@"
python3 tests/SM-8-point/verify.py --signed "$work/run" --mg "$work/run" \
    --seed 8121649 --points 100000 --legs "$@"
"$work/build/hepcat-sm-eight-residues" models "$work/run" "$work/cuts" 8121649 4 \
    --samples-per-cut 4
python3 tests/SM-8-point/check_cuts.py --cuts "$work/cuts" --seed 8121649 --legs "$@"
```

The driver expands all photon and gluon helicities. For separate jobs use
`--freeze-only`, `--signed-only` and `--mg-only` with fresh directories.
The signed run also accepts `--state N` for one helicity. Supply every
signed directory to `--signed` and the complete MadGraph directory to `--mg`.
The verifier checks that both comparisons use the same expression for each
helicity. The signed check uses HEPCAT's independent Feynman implementation.
The MadGraph check compares the squared amplitude for each photon and gluon
helicity assignment and the full polarization sum, with matching parameters,
diagonal quark mixing and zero widths. Precision replays preserve the
original differences. CalcHEP is not required as a separate numerical engine.

For a slow MadGraph comparison, the same generated validator can run
separate ranges of one seeded sample. For example, use `--points 10000`
with `--point-offset` set to 0, 10000, ..., 90000. The verifier accepts
the ten individual reports under `ranges/` if their launch records,
executable hashes, frozen expressions, configurations, seed and offsets
agree. It checks each report and requires complete coverage without overlap.
See [the range test](verify_check.py) for the directory layout and receipts.

## Interpreting the residue check

The residue driver reads the frozen expressions and uses model 1 to
identify the allowed poles. With `--poles-only`, this needs no model 2
files. The residue checks use model 2 through six points.
It compares signed residues for four-point times six-point and five-point
times five-point products. With four samples per cut it checks all four
branches for each of three parameter assignments. Color projections can
increase the reported sample counts.

The three-point times seven-point products are listed as `SKIPPED` with
their missing inputs. The driver does not replace these missing amplitudes
by zero. A missing lower input on another cut requires investigation.
`AVAILABLE_PASS` means the sampled available residues agree and no
unphysical denominator or explicit reference spinor was found. This
focused check does not test the high-energy limit. Numerical agreement
provides evidence at the sampled points.

An allowed channel can have a vanishing lower amplitude. In the sample
with three gluons of like helicity, either intermediate helicity gives a
zero four-gluon amplitude. The table omits these zeros. If the final
expression also has no denominator for that channel, the driver verifies
both zeros using the cubic amplitudes and the matched four-vector contact
in the minimal gauge sector. It then checks the residue of the frozen
expression against zero on the same branches and color projections used
for the other products. Missing entries alone never justify a zero target.

The raw report uses `Spurious` for a sampled zero residue even when the
denominator is already absent. The detail column distinguishes this case
from a cancellation between terms. The audit counts a successful check
in `zero_targets` and in the corresponding four-by-six or five-by-five
total. It checks the individual labels against `allowed.tsv` and rejects
omissions, duplicates and skips without an appropriate seven-point input.

The family selection writes `parents.tsv` with both external leg numbers,
the crossed species, the seven-particle multiset and its tree connectivity.
This count can differ from the number of skipped poles. The latter is
reported per helicity and groups exchanges at the same pole.
All eight-point expressions and validation reports stay outside the model.
