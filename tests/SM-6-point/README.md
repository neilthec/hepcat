# Six-point Standard Model amplitudes

The inventory contains one family for each distinct multiset of external particles connected by a tree in SM model 1. It keeps flavors and charges explicit. For each family it lists every labeled photon and gluon helicity, including assignments whose amplitude can vanish. One crossing per family specifies the two incoming particles for the numerical checks.

From the HEPCAT repository root, generate the manifest, check its coverage against the matched Feynman model, and build the two drivers.

```sh
python3 tests/SM-6-point/inventory.py --output tests/results/sm-six-point/inventory.tsv
python3 tests/SM-6-point/inventory_check.py
cmake -S tests/SM-6-point -B tests/results/sm-six-point/build -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/sm-six-point/build --parallel 4 --target hepcat-sm-six-point hepcat-sm-six-validate
```

Set `HEPCAT_SPINAS_DIR`, `HEPCAT_CALCHEP_DIR` and `HEPCAT_MADGRAPH_DIR` to the three installed packages. Use a double-precision SPINAS build for comparisons on common double-precision momenta. The signed constructive calculation has its own precision. Use a compute-node scratch directory for `HEPCAT_TMPDIR` and a shared directory for the campaign. From the `factorization` branch on a Slurm login node, run

```sh
work=tests/results/sm-six-catalog
build=tests/results/sm-six-point/build
python3 tests/SM-6-point/campaign.py start --work "$work" \
  --manifest tests/results/sm-six-point/inventory.tsv \
  --native "$build/hepcat-sm-six-point" --external "$build/hepcat-sm-six-validate" \
  --pool --parallel 16 --cpus 2 --chunk 8
python3 "$work/pool/tools/pool.py" status --work "$work"
```

The signed check compares each constructed helicity amplitude with the built-in Feynman calculation. With all helicities available, CalcHEP checks the polarization sum. MadGraph checks each photon and gluon helicity assignment and their sum. Each comparison requires 100,000 phase-space points. A CalcHEP precision replay keeps the original outliers and reports whether every one agreed at higher precision.

The pool draws families from all sectors in turn. Here Slurm can run 16 families at once with two CPUs each. Each lane queues up to eight array tasks with one running at a time. A fresh task gets the full requested wall time. While one family is slow, other lanes keep drawing new families. Use a concurrency appropriate for your cluster. The status table counts families with complete signed checks and families with complete signed, CalcHEP and MadGraph checks. Each family keeps its expressions, inputs, seed and reports under `$work/sectors`.

To move an existing sector-by-sector campaign to the pool, run `python3 tests/SM-6-point/pool.py start --work "$work" --parallel 16 --chunk 8`. Each active original worker keeps a slot until it finishes. Its family is excluded from the new queue. Prior failed families are listed in `$work/pool/deferred.json`. If a worker disappears mid-calculation, its assignment and available Slurm exit record remain available in `$work/pool`. An interrupted assignment needs verification. To stop new work, create `$work/STOP`. After removing it, run `pool.py resume --work "$work"`. Once all workers have finished, use `pool.py retry --work "$work"` to revisit outstanding families with the same frozen binaries and models. For changed binaries or models, start a campaign in a new work directory.

For a symbolic transverse run, set `HEPCAT_TRANSVERSE_OUTPUT` to a new file path before invoking the native `test_transverse_expression` executable. It writes the ordered external particles, masses and exact expression, storing each common subexpression once. The runner checks that the saved expression reads back identically before the independent signed comparison. Read the final status from the run log. The file contains a candidate even when a subsequent validation fails. To load it in C++, use `sm_catalog::read_expression(stream, arena)` from `expression-archive.hpp`, then construct `amp_expression(arena, saved.root, saved.masses)`.
