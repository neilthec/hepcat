# Massive weak boxes in charged-lepton annihilation

These files are an external validation of the four-link contribution in
Feynman gauge. This contribution depends on the gauge and on the split
between the two-line and single-line corrections. It is one part of the
virtual electroweak correction.

## Selection and normalization

[MG5_aMC 3.8.1 and the electroweak UFO](../sm-loop-madloop/README.md)
supply all vertices and amplitudes. MadLoop generates separate neutral
and charged boxes with the coherent photon, Z, neutral Goldstone and Higgs
tree amplitude in both runs. The native color sums are retained. Only
the numerical model parameters come from HEPCAT, via
[the model 1 reader](../ew-charged-pair-madloop/physical.py).

The script uses a private copy of the UFO with counterterms and external
leg renormalization omitted. A four-fermion box in this gauge has at most
two powers of loop momentum over four quadratic denominators. It is UV
finite and carries no local four-fermion rational counterterm. All exchanged
bosons in these loops are massive, so there is no soft photon singularity.
The MadLoop filters select four loop lines, exclude photons from the loop
and distinguish the sectors by their fermions.

* `neutral.csv` selects the electron in the loop. Both orders of the
  final fermions and all choices from Z, neutral Goldstone and Higgs give
  18 boxes.
* `charged.csv` selects the electron neutrino and the weak partner of
  the outgoing fermion. The four choices use the W and its charged
  Goldstone at the two links. The top and bottom cases test opposite
  charge flows.

For each row, `energy` is the center-of-mass energy in GeV and `costheta`
uses the angle between the incoming and outgoing fermions. The signed
`finite` coefficient is the real interference $2\,\mathrm{Re}(B^*V)$.
The files retain the two pole coefficients. All four columns include
the final color sum. Both sector tables sum over helicities and divide
by four for the incident average. The values are dimensionless with no
phase-space or flux factors. The table `helicity.csv` gives the same
coefficients at 500 GeV and cosine 0.3 for each fixed spin assignment,
without the incident average. The four signs give twice the physical
helicities in incident fermion, incident antifermion, outgoing fermion,
outgoing antifermion order.

| Channel | Beam | Final pair | Incoming mass (GeV) |
| --- | --- | --- | ---: |
| et | electron | top | 0.0005 |
| eb | electron | bottom | 0.0005 |
| em | electron | muon | 0.0005 |
| xt | diagnostic | top | 35 |
| xb | diagnostic | bottom | 35 |

For the diagnostic, change both electron mass and Yukawa input to 35 GeV.
Otherwise all pole masses and Yukawa inputs match model 1, with identity
quark mixing and zero widths. The reference scale is $M_Z$.

## Numerical controls

The two sector tables each have 105 rows covering three energies and
seven angles for five channels. The fixed-helicity table has 160 rows.
CutTools runs with its quadruple precision integrand and a OneLOop
on-shell threshold of $10^{-9}$ GeV$^2$ after initialization. We require
status 120, check the angular dependence of the Born square and recover
each unpolarized sample at 500 GeV and cosine 0.3 by summing the fixed
helicities and dividing by four. Fixed-helicity calls come last because
the selected helicity persists in MadLoop.

We repeat all comparisons with reversed propagator order and with the
scale doubled. The finite coefficients agree to the saved digits. The
largest pole residual and change under reversal are both below
$7\times10^{-34}$ in units of the spin-averaged Born square. This small
number measures numerical pole cancellation inside MadLoop. It does
not measure the accuracy of the finite parts.

## Absorptive part

The ordinary virtual interference returns the real projection. To check
the imaginary parts as well, `imaginary.py` compiles one extra object
from the generated CutTools interface in the private build. MadLoop
already multiplies by the complex conjugate of the Born amplitude before
reduction. In the finite coefficient of that object we replace `DBLE`
by `DIMAG` and link a separate executable. The ordinary MadLoop object
and executable remain unchanged. The auxiliary result is
$2\,\mathrm{Im}(B^*V)$, summed over final colors, with the same
normalization as the fixed-helicity real part. It is a diagnostic and
does not enter a cross section.

`imaginary.csv` covers the bottom and muon channels with the model
masses, at 500 GeV with cosine 0.3 and 750 GeV with cosine 0.79. We
retain both sectors and all 16 spins, giving 128 comparisons. We verify
that the Born square and the pole coefficients match the unmodified
executable, and test reversed propagator order as above.

## Regeneration

Use the [electroweak UFO and MG5_aMC installation](../sm-loop-madloop/README.md),
GNU Fortran, a C++ compiler, Make, Python 3.9 or later and NumPy. Start
in the repository root with absolute paths without spaces.

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results
work=$(mktemp -d "$root/tests/results/weak-box.XXXXXX")
cd "$work"
python3 "$root/tests/checks/ew-weak-box-madloop/boxes.py" "$MG5" "$UFO"
python3 "$root/tests/checks/ew-weak-box-madloop/imaginary.py"
```

The first script writes the three native MadLoop tables to the temporary
working directory. It accepts `--reuse` there for existing exports. The
second script uses the same directory to generate the imaginary table.
