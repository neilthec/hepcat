# Crossed real emission with MadGraph

The standalone tree generator in MG5_aMC 3.8.1 produces the squared
matrix elements in `real.csv` for $u\bar u\to Zg$ (`uU`) and
$ug\to Zu$ (`ug`). MadGraph sums over final spins and colors and
divides by 36 and 96, respectively, for the incoming states. No flux,
phase space, PDFs or subtraction terms are included.

The model is the bundled `loop_sm-no_widths` with massless up quarks,
$\alpha^{-1}=132.507$, $\alpha_s=0.118$, $M_Z=91.188$ GeV and the
derived $M_W=80.41900244575616$ GeV. The `energy` column gives the
partonic center-of-mass energy in GeV. The `cosine` is measured from the
incoming u to the outgoing **massless** particle. That particle has
energy $(s-M_Z^2)/(2\sqrt{s})$. The scan includes both collinear ends
at $1-|\cos\theta|=10^{-4},10^{-6}$ and approaches threshold down to
$\sqrt{s}/M_Z-1=10^{-5}$ at two angles. This gives 31 points in each
channel.

## Reproduction

Use MG5_aMC 3.8.1 with Python 3.9 or later, GNU Fortran and Make.
Start in the repository root and provide the absolute installation path.

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
mkdir -p tests/results/initial-madgraph
cd "$(mktemp -d tests/results/initial-madgraph/run.XXXXXX)"
python3 "$root/tests/checks/initial-madgraph/crossed.py" "$MG5"
```

The script generates and compiles in a private copy and writes
`real.csv` and the raw outputs in that directory. Rerun without the
path argument in the same directory to reuse the generated processes.
The Fortran driver passes on-shell kinematics to MadGraph's `SMATRIX`
and does not read HEPCAT amplitudes.
