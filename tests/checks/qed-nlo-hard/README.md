# Independent check with a soft energy cutoff

Use the [standalone MadLoop test](../qed-nlo-madloop/README.md) first.
Pass 32 as its optional last argument for the paper's quadrature. Both 16
and 32 nodes work. Keep its scratch directory, including the private MG
installation. From the HEPCAT root, with NumPy, SciPy and gfortran available,
use a new empty directory and the absolute path to that completed test.

```sh
root="$PWD"
real=$(mktemp -d "$root/tests/results/mg-real.XXXXXX")
cd "$real"
sh "$root/tests/checks/qed-nlo-hard/run.sh" "$scratch"
```

This uses only standalone MadGraph matrix elements in one-species QED.
It does not link HEPCAT or use MadFKS. The inputs and cuts are those in
[the fixed-order comparison](../qed-nlo-native/README.md). The test
integrates the real tree for photon energy above 0.0001 GeV and in an
additional interval from 0.00001 to 0.0001 GeV. For identical photons the
energy is that of the softest one. The leading soft approximation below
each cutoff is combined with the two-body MadLoop tables. The hard
integrals sample photon energy logarithmically. Each of ten independent
scramblings uses 32768 Sobol points per interval. The quoted error is
the standard error of their mean. Both cuts share samples, and the
errors exclude power corrections from the neglected terms below the cut.

See `slicing.tsv` for the Born, virtual plus soft, hard, total and error in
pb. The small files with suffix `.hard` and the angular tables are
sufficient to rerun `python3 combine.py VIRTUAL_DIRECTORY HARD_DIRECTORY`.
The comparison is an additional test of the treatment of massive beams
in the full MadGraph calculation and of the local HEPCAT subtraction.
