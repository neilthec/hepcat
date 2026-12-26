# Nine-point Standard Model sewing checks

Can HEPCAT construct a nine-point amplitude without a table of lower
amplitudes? The only inputs to sewing are the 71 three-point amplitudes
and the **local** four-Higgs interaction in model 1. The driver saves the
result for each labeled photon and gluon helicity before any comparison.
It never adds the sample to a model file.

The [sample](sample.py) covers 100 families in 18 sectors, including QCD,
electroweak and mixed processes. Its 274 assignments cover all 30 interacting
particle species. To select the families, replace each pair of legs that can
meet at a cubic vertex by the crossed intermediate particle. Reject a family
if any resulting eight-particle list matches the [eight-point sample](../SM-8-point/sample.py)
or an additional exclusion in `sample.py`, allowing permutations, charge
conjugation and generation changes within doublets. This also excludes nine
gluons and nine Higgs bosons. The sample tests coverage of the theory.
It does not measure average performance across all nine-point processes.

## Build and prepare the inputs

Run the blocks in order in one Bash session from the HEPCAT root. Use
CMake 3.18 or newer, C++17, GMP with its C++ bindings, Python 3 and
`shasum`. For the external comparison install SPINAS, MadGraph and a
Fortran compiler. The driver looks for sibling directories `../spinas`
and `../MadGraph`. Set `HEPCAT_SPINAS_DIR` and `HEPCAT_MADGRAPH_DIR`
to their absolute paths for other locations. Use a compute node for
large families. Start with a fresh work directory.

```bash
set -euo pipefail
root=$(pwd -P)
src="$root/tests/SM-9-point"
work="$root/tests/results/sm-nine"
workers=1
cmake -S "$src" -B "$work/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/build" --parallel "$workers"
(cd "$work/build" && ctest -R "^(zero_color_factor|ordered_fermion_factor)$" --output-on-failure)
driver="$work/build/hepcat-sm-nine-point"
residues="$work/build/hepcat-sm-nine-residues"
python3 -B "$src/sample_check.py"
python3 -B "$src/sample.py" --output "$work/plan"
python3 -B tests/SM-6-point/sewing_seeds.py --models models --output "$work/seeds"
python3 -B "$src/driver_check.py" "$driver"
```

`sample.tsv` lists the families, `inventory.tsv` the individual helicity
assignments and `parents.tsv` the possible three-point times eight-point
partitions. The seed directory must contain model 1 alone. The driver
check uses three signed probes and tests the export without running
MadGraph. These probes do not count toward the study. The color regression
checks that a lower amplitude calculated to be exactly zero contributes zero
even when several color tensors are possible. A missing lower amplitude
remains unavailable, and an ambiguous nonzero color factor still fails.
The fermion regression sews a pair of identical neutrinos and the conjugate
case. It checks that storing and retrieving each complete lower amplitude
preserves its signed expression. The residue check uses the same
`with_factorization_amplitude` operation to retain the original leg order.

## Reproduce one family

Row 62 has all-incoming legs `ne Ne ne Ne nm Nm nl Nl h`. Numerical tests
cross legs 3 through 9. Change `row` to select another family. Keep the
leg order and the seed 9122600 plus the row index. The first photon or
gluon changes helicity fastest, starting at positive helicity.

### 1. Sew and freeze

Give the [driver](../SM-7-point/construct.cpp) an empty working directory
and an empty reference root. Only the restricted seeds accompany the
particle list. Save a separate checksum for each expression.

```bash
row=62
seed=$((9122600 + row))
points=100000
read -r -a legs <<< "$(awk -F '\t' -v i="$row" '$1 == i {print $4}' "$work/plan/sample.tsv")"
test "${#legs[@]}" -eq 9
run="$work/family-$row"
mkdir "$run" "$run/empty"
(
  cd "$run/empty"
  "$driver" . "$work/seeds" "$run/frozen" "$points" "$seed" "$workers" "${legs[@]}" --freeze-only
)
test "$(cat "$run/frozen/status")" = FROZEN
shasum -a 256 "$run"/frozen/expressions/*.expr > "$run/graphs.sha256"
```

### 2. Check the residues and high-energy behavior

The [residue driver](check-residues.cpp) now constructs the lower
amplitudes needed on each cut from the same elementary inputs. It checks
the three-point times eight-point, four-point times seven-point and
five-point times six-point products against the frozen expression.
Contributions sharing a pole enter one coherent sum. The checks also
cover nonphysical denominators, reference independence, the fixed-angle
`E^-5` bound and finiteness at 100,000 phase-space points per assignment.

```bash
"$residues" "$work/seeds" "$run/frozen" "$run/cuts" "$seed" "$workers" --samples-per-cut 4
for graph in "$run"/frozen/expressions/*.expr; do
  state=$(basename "$graph" .expr)
  test -s "$run/cuts/$state/audit.tsv"
done
```

### 3. Compare signed amplitudes

Only this stage opens the independent Feynman model. It compares the
signed amplitudes at 100,000 points for each assignment.

```bash
"$driver" "$root" "$work/seeds" "$run/signed" "$points" "$seed" "$workers" "${legs[@]}" \
  --from-frozen "$run/frozen" --signed-only
test "$(cat "$run/signed/status")" = SIGNED_PASS
```

### 4. Compare squared amplitudes with MadGraph

The driver exports the frozen expressions as a compact SPINAS graph.
MadGraph checks each fixed photon and gluon helicity assignment and the
polarization sum at the same 100,000 points, with matched parameters,
diagonal quark mixing and zero widths. The time allowance below applies
to preparing the reference code.

```bash
HEPCAT_MG_PREPARATION_SECONDS=7200 HEPCAT_GRAPH_FILE="$run/mg/project/process.hcg" \
  "$driver" "$root" "$work/seeds" "$run/mg" "$points" "$seed" "$workers" "${legs[@]}" \
  --from-frozen "$run/frozen" --mg-only
test "$(cat "$run/mg/status")" = MG_PASS
test -s "$run/mg/project/process.hcg"
```

## Verify the whole family

Keep the archive in place. The two numerical stages link to its expression
files and the residue reports record their absolute paths.

```bash
shasum -a 256 -c "$run/graphs.sha256"
python3 -B "$src/verify.py" --frozen "$run/frozen" --signed "$run/signed" \
  --cuts "$run/cuts" --mg "$run/mg" --legs "${legs[@]}" --seed "$seed" \
  | tee "$run/verification.json"
```

Require a successful exit and `"status": "PASS"` in the verification report.
For a family with `n` assignments the required counts are `100000 * n`
signed comparisons and `100000 * (n + 1)` MadGraph comparisons. A precision
recheck concerns the original point and counts only once. Preserve the
original reports and seed if a stage fails. Use a fresh output directory
to repeat that stage against the same frozen expressions.
