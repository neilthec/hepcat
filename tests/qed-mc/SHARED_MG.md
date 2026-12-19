# MadGraph reference for the shared QED sample

This test evaluates the standalone MadGraph matrix element at momenta drawn by
`shared.py`. A MadEvent survey is a separate integration. The shared sample
isolates differences in the integrand by using identical points and weights
for the independently generated matrix element and the two stored amplitudes.

Run the commands below from the publication repository root. Use a Python
interpreter supported by the local MadGraph installation, GNU Fortran and a
C++17 compiler. Build into a fresh directory for a new run.

## Generate new references

```sh
sample=tests/results/qed-mc/new-shared
python3 tests/qed-mc/shared_mg.py --madgraph /path/to/MG5_aMC --out "$sample/mg"
python3 tests/qed-mc/shared.py --root "$sample" --engines mg
```

For one family, pass e.g. `--family 5-1` to the first command and `5-1` before
`--engines mg` to the second. The tag is external legs followed by the total
number of charged pairs. The preparation step runs
`source/internal/export/madgraph-runtime.py` once per family. It imports
`sm-full` privately, allows only electrons, positrons and photons, sets all
widths to zero and requests native standalone output. The code checks the
generated helicity count and QED tree count before accepting a new library.
Large builds can take substantial time. Starting at eight legs, it limits
the length of generated Fortran sums and disables compiler optimizations for
the standalone reference to limit compiler memory. The runtime returns the
native fixed-helicity squared matrix element through `hepcat_mg_evaluate`.
The wrapper supplies momenta, helicities and the color-singlet indices.
No amplitude from either HEPCAT model enters the reference calculation.

## Reuse a verified native cache

The local validation used independently generated MadGraph libraries imported
into `tests/results/qed-mc/shared/mg/native`. This disposable cache contains a
manifest with the original generation commands, a library and the original
`param_card.dat` and `ident_card.dat` for each family. For this older manifest,
the header of each signed diagram list supplies the original graph count.
No stored cross sections, helicity rates or kinematic grids are used.

```sh
cache=tests/results/qed-mc/shared/mg/native
sample=tests/results/qed-mc/new-shared
python3 tests/qed-mc/shared_mg.py "$cache" --out "$sample/mg"
```

The script checks the reference hashes, writes private active cards and
records their hashes and leg permutations in `references.json`. The original
cards in the imported cache use the amplitude test parameters. Only the
private cards `card-N-K.dat` are loaded for integration. They set the electron
mass and its Yukawa mass input to 0.0005 GeV and the inverse fine structure
constant to 4π/(0.31333)². Always use the preparation script to build the
driver and its matching job files together.

## Data and normalization

```sh
"$sample/mg/shared_mg" 5 1 momenta.bin rates.bin
```

The input is a contiguous native-endian array of doubles with dimensions
`[points][legs][4]`, ordered as energy and Cartesian momentum components in
GeV. All energies are physical and positive. The first two legs are incoming
electron and positron. Outgoing electron-positron pairs alternate in that
order, followed by photons. The driver reorders these slots according to the
actual generation command, including the reversed charge order in the
imported three- and four-pair libraries.

Each output double is the sum of the fixed-helicity squared matrix elements
over all 2ⁿ assignments, divided by 4 for the incoming spin average and by
`g! ((k-1)!)²` for identical outgoing particles, where `g = n - 2k`.
The phase-space sampler applies the flux, integration weights, acceptance
and pb conversion separately. Use a new sample directory for a fresh
comparison because `shared.py` resumes from existing output files.
