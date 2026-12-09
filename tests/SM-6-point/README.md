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
  --native "$build/hepcat-sm-six-point" --external "$build/hepcat-sm-six-validate"
python3 tests/SM-6-point/campaign.py status --work "$work"
```

The signed check compares each constructed helicity amplitude with the built-in Feynman calculation. With all helicities available, CalcHEP checks the polarization sum. MadGraph checks each photon and gluon helicity assignment and their sum. Each comparison requires 100,000 phase-space points. A CalcHEP precision replay keeps the original outliers and reports whether every one agreed at higher precision.

The status table distinguishes families that passed the signed comparison from families that passed all three checks. Each family keeps its expression, input parameters, seed and reports under `$work/sectors`. A failed or interrupted family remains visible in its sector. After correcting the cause, run `campaign.py resume --work "$work" --retry-incomplete` to revisit outstanding families. The campaign checks saved receipts before reusing them.
