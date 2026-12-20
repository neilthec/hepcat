# Real photon emission in W and Z decays

The standalone MG5_aMC 3.8.1 tree calculation in `real.csv` covers
$W^+\to\nu_e e^+\gamma$ (`ne`), $W^+\to u\bar d\gamma$ (`u`) and
$Z\to e^-e^+\gamma$ (`e`). All three daughters are massless.
MadGraph includes photon emission from the W in both charged decays.
The `born` column contains the complete radiative tree square, summed
over final spins and colors and averaged over the three parent spin
states. It includes no phase space, subtraction term or flux factor.

The inputs match the [virtual decay checks](../neutral-madloop/README.md)
at their central point. The bundled `loop_sm-no_widths` model takes
$\alpha^{-1}=132.507$, $M_Z=91.188$ GeV and
$G_F=\pi\alpha/[\sqrt{2}M_W^2(1-M_W^2/M_Z^2)]$ so that its derived
$M_W$ equals $80.419$ GeV. The CKM matrix is the identity.

The photon is daughter 3. In GeV squared, $s_{13}=2p_1\cdot p_3$ and
$s_{23}=2p_2\cdot p_3$ are positive, with the fermion and antifermion
ordered as above. The grid includes soft, collinear and interior points.
The two ratios $(s_{13},s_{23})/M_W^2=(0.25,0.125),(0.40,0.20)$ test
the radiation zero at $s_{13}=2s_{23}$ for the quark pair. The table
preserves the raw residuals. Two more rows straddle the second zero.
The probe checks masses and reconstructed invariants, then repeats
each point after rotating the three-momenta.

## Reproduction

Use MG5_aMC 3.8.1, Python 3.9 or later, GNU Fortran and Make.
From the repository root run

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
mkdir -p tests/results/radiative-mg
cd "$(mktemp -d tests/results/radiative-mg/run.XXXXXX)"
python3 "$root/tests/checks/radiative-madgraph/radiative.py" "$MG5"
```

The script copies MadGraph into the empty scratch directory and writes
`real.csv` and the raw output there. Repeat without the path argument
to reuse the exported code. The reference uses MadGraph's `SMATRIX`
without any HEPCAT matrix elements.
