# Weak vertex triangles with two internal bosons

These tables test the terms obtained with the vector dual dyads in
$e^-e^+\to t\bar t,b\bar b,\mu^-\mu^+$. The test includes the Higgs
interaction wherever it occurs. This is a projection of the vertex,
so the comparison is made before adding the longitudinal products.

## Exact selection

Use the [MadGraph5_aMC@NLO 3.8.1 electroweak UFO](../sm-loop-madloop/README.md).
The generator reuses the isolated model, parameter matching, Fortran
driver and imaginary projection from the
[weak box comparison](../ew-weak-box-madloop/README.md). MadLoop uses
Feynman gauge in this independent calculation. Its massive vector
contraction gives the same tensor as the dual dyad sum in HEPCAT.
No HEPCAT couplings, numerator, integral or counterterm are used to
generate the reference. Only input parameters come from model 1.

The MadLoop filter selects three loop lines. Two are physical boson
species and one is a fermion. The virtual contribution has no photon
or gluon **inside** the triangle. An additional filter on the particle
attached to the triangle excludes the neutral Goldstone (PDG 250) on
the exchange joining it to the other external pair. The inner selection
already excludes all charged and neutral Goldstones. This leaves the
following products, on both the incident and final fermion lines.

| Sector | Particles inside triangle | Exchange at center | Count per line |
| --- | --- | --- | ---: |
| Neutral | $f,Z,Z$ | Higgs | 1 |
| Neutral | $f,h,h$ | Higgs | 1 |
| Neutral | $f,Z,h$ or $f,h,Z$ | $Z$ | 2 |
| Charged | $f',W^+,W^-$ | photon, $Z$ or Higgs | 3 |

Here $f$ is the fermion on that line and $f'$ its weak partner.
The generator checks that 8 neutral or 6 charged loops survive. The
unfiltered tree has all four amplitudes, including neutral Goldstone
exchange. This last tree term is necessary to reproduce the complete
massive tree in the interference. It is not an additional loop term.

MadLoop supplies the Born and triangle amplitudes. The private UFO
omits external field subtractions, UV counterterms and local $R_2$
vertices. CutTools reduces the four-dimensional numerator with
dimensionally regulated denominators and includes $R_1$. For these
samples the triangles have no soft or collinear singularity. They
can have a UV pole. This test excludes the longitudinal completions,
the other weak products and the subtractions required in a physical
rate. In particular the projected numbers are not physical rates.

## How to read the tables

The quantities after the helicity labels or scale are the Born square,
double pole, single pole and finite part of $2\,\mathrm{Re}(B^*V)$, then
the finite part of $2\,\mathrm{Im}(B^*V)$. The auxiliary imaginary
projection changes only the last real projection of the finite term
inside a separately linked executable. The tree and poles agree with
the native output. The reference includes the final color sum. All
entries are dimensionless, before flux and phase space.

The averaged table sums over all spins with an incident average of
$1/4$. The fixed-helicity table gives the 16 contributions at 500 GeV
and cosine 0.3 without this average. The four signs give twice the
physical helicities of the incoming fermion, incoming antifermion,
outgoing fermion and outgoing antifermion, in order. The cosine is
between the two fermion momenta. Energies, masses and the scale are
in GeV.

| Channel | Final fermion | Beam mass |
| --- | --- | ---: |
| et | top | 0.0005 |
| eb | bottom | 0.0005 |
| em | muon | 0.0005 |
| xt | top | 35 |
| xb | bottom | 35 |

Use model 1 masses and couplings with zero widths and identity quark
mixing. For the two diagnostic channels change both electron mass and
Yukawa mass to 35 GeV. The ordinary scale is $M_Z$.

## Checks

The 210 spin averages cover 400, 500 and 750 GeV at seven angles for
each channel and sector. At 500 GeV and cosine 0.3 the 160 fixed
helicity results recover the corresponding spin averages after summing
and dividing by four. All calls use quadruple precision CutTools,
OneLOop on-shell threshold $10^{-9}$ GeV$^2$ and require status 120.
The double poles vanish. In the neutral sector each triangle has at
most one momentum in its numerator and the UV residue vanishes.
In the charged sector the triple-vector interaction allows two momenta
and a UV pole remains. Reversing the loop order changes the coefficients
by at most $2.85\times10^{-36}$ of the spin-averaged Born square.
Doubling the scale changes the
finite real coefficient by the single pole coefficient times
$\log 4$ and leaves the imaginary part unchanged. The largest residual
of the scale check divided by the spin-averaged Born square was
$5.58\times10^{-17}$.

## Regeneration

Use the [MadLoop setup](../sm-loop-madloop/README.md) with Python 3.9
or later and GNU Fortran. Run with absolute paths without spaces from
the repository root.

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results
work=$(mktemp -d "$root/tests/results/boson-vertex.XXXXXX")
cd "$work"
ref="$root/tests/checks/ew-boson-vertex-madloop"
python3 "$ref/vertex.py" "$MG5" "$UFO"
diff -u "$ref/averaged.csv" averaged.csv
diff -u "$ref/helicity.csv" helicity.csv
```

Pass `--reuse` from the same working directory to reuse the six generated
projects. Last digits can vary across compilers. The raw output of each
scan remains in the working directory.
