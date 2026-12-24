# Independent massive counterterms in native MadFKS

The electroweak beam implementation uses MadGraph's tree, real and virtual
matrix elements, including the UFO rational terms. The test model replaces
its massless-light-fermion UV prescription with local on-shell terms.
The generator writes these terms into the private export before MadFKS
compares the single poles. It checks the spin-summed Born square against
MadGraph each time. HEPCAT amplitudes and cross sections never enter this
reference. A calculation using this model checks the agreed renormalization
scheme. Stock MG5_aMC has different assumptions.

The independent variations are explained in the fixed-point tests for
[neutral bosons producing a charged pair](../../checks/neutral-charged-madloop/),
[charged bosons producing a fermion pair](../../checks/charged-current-boson-madloop/)
and [charged vector pairs](../../checks/charged-boson-madloop/).
For a two-body Born process the scattering plane can be chosen so the
tree and its local variation have real spinor components, apart from the
absorptive shifts. The latter drop out of the real interference. We sum
final colors and spins and average initial polarizations. Both chiral
field residues and the internal fermion mass variation are included.
The neutral mixing terms and the vector and scalar parts of a charged
exchange must be varied separately. An external W also contributes its
own electromagnetic pole. The electromagnetic calculation uses real
pole masses and the Thomson charge. The QCD option here keeps all
Yukawa masses on shell and matches the native strong coupling at the
model Z mass. The QCD local term is proportional to the square of the
strong coupling. Its coefficient is rescaled using the actual native
coupling in each call. This matters because the pole driver and MINT
can choose different scales.

## Checks independent of a MadFKS run

From the checkout root, with Python, mpmath, NumPy, SymPy and gfortran
supporting real kind 16, run

~~~sh
d=tests/SM-1-loop-inventory/native-neutral
python3 -B "$d/ew-check.py"
python3 -B "$d/gluon-weak-check.py"
~~~

The first script compiles the local interference and compares the Born,
finite and single-pole coefficients to the independent spin-by-spin
Python variations at four energies, angles and scales. The two displaced
scales check the scale logarithm multiplying the pole. The comparison
normalizes each difference by the corresponding Born square. For a
single sector use `--beams neutral`, `--beams charged` or `--beams pair`.
For a single order use `--order QED` or `--order QCD`.

| Initial and final states | EW points | QCD points |
|---|---:|---:|
| Two neutral bosons into a massive fermion pair, both beam orders | 324 | 216 |
| One or two incident W bosons into a fermion pair | 192 | 96 |
| Two bosons into a W pair | 28 | 0 |
| W and gluon into a quark pair | 36 | 36 |

The W and gluon check uses the [gluon and quark records](../../checks/gluon-quark-madloop/).
We include the color trace $4/(8\cdot3\cdot2)$ with both beam spin
averages and vary the scale at each of the three benchmark directions.
The strong coupling subtraction in the six-flavor scheme is a pure pole
and does not contribute a finite scale logarithm. At a different strong
coupling the Born and EW terms scale with its square, and QCD with its
fourth power. These local tests do not check initial-gluon factorization.

The counts include repeated tests with the two *beams* interchanged
for distinct neutral bosons. They do not count a scattering reaction
with different incident particles. These are checks of the local
insertion only. They do not certify a MadLoop evaluation, a real
emission, the FKS counterevents or a cross section.

## Native export settings

In a private MG5_aMC 3.8.1 copy use `ew.prepare_ew(root)` to create
the massive restriction. Generate a single correction order with
`QED=2 QCD=0 [QED]` or `QED=2 QCD=0 [QCD]`. Use the physical particle
labels, including both members of the actual doublet. After native
integration card setup call
`ew.configure_ew(folder, field, beam, order)` from the work directory.
The arguments identify the first outgoing particle and the two incident
particles in the following order.

* For `AA`, `AZ`, `Ah`, `ZZ`, `Zh`, `hh` use the charged fermion label
  first, or `W+` for a W pair.
* For `W+W-` use the fermion label first, including `ne`, `nm` or `nl`
  for a neutrino, or `W+` for a W pair.
* For `W+A`, `W+Z`, `W+h` put the neutrino or up-type quark first.
  For the opposite charge put the corresponding antiparticle first.
  For instance `W-Z` with `T` means
  $W^- Z\to\bar t b$. The fixed-angle replay uses unequal daughter
  energies where needed.

## Light-quark masses in the finite QCD terms

The source UFO includes the scalar rational term of the internal quark
two-point function for the top and bottom slots only. For a massive
quark of flavor $q$ its coupling in UFO conventions is
$$
 i\,\mathrm{lhv}\,\frac{g_s^2 C_F}{16\pi^2}\,2m_q,
 \qquad C_F=\frac{N_c^2-1}{2N_c}.
$$
This term is finite. A pole check alone cannot detect its absence.
For instance, at $800$ GeV and $\cos\theta=0.27$ the discrepancy between
the native and standalone finite QCD interferences for
$gZ\to c\bar c$, divided by the Born square, was $1.26\times10^{-5}$
before matching the light-quark masses and $1.85\times10^{-15}$ after.

For the affected QCD corrections, `massive.py` and `gluon_fks.py` call
[`quark_r2.extend(root)`](quark_r2.py) after creating the private UFO
and before importing it. We copy its top coupling and vertex, checking
the same substitution for the bottom, and use the four physical masses
for $u,d,c,s$. The correction acts only on the exchanged quark. For
$W^+W^-\to c\bar c$ the exchanged quark is the strange quark. The
Yukawa couplings and their counterterms are unchanged. The audit
checks the flavor in the generated double and quadruple precision
calls. For two neutral electroweak beams `integrate.py` already uses
the massive top or bottom slot at the requested mass.

Replay the virtuals from the completed reference directories against
the standalone MadLoop calculation, which uses the massive slots.
For example, set `g` and `w` to the work directories for indices
16 of `gluon_fks.py` and 49 of `massive.py`, respectively, then run

~~~sh
python3 -B "$d/gluon-point.py" --qp "$g/ref16"
python3 -B "$d/ew-point.py" --order QCD --qp "$w/ref49"
~~~

For reversed daughter order the cosine changes sign to follow the same
tagged particle. Both commands build the probes in temporary copies.
To use all the matching standalone angles from a radiation survey,
pass `--virtual /path/to/virtual.csv` to `ew-point.py`. The file
contains the independently generated MadLoop coefficients. The replay
requires the same process and rejects duplicate phase-space points.
Omit `--qp` to test the native precision selection used by the integration.

## Fixed-energy radiation from a massive beam

`massive.py` restricts initial splittings in its private generator copy
to preserve both incoming species. No parton distribution or photon
density is used. In a charged beam calculation a photon may still be
radiated from either charged massive leg. MG5_aMC 3.8.1 usually maps an
initial-state emission by varying the incident momentum fractions. Its
fixed-energy driver stops for such a sector. We replace that map only
for two-body scattering with fixed massive emitters and a single
additional photon. The native Born, real, virtual, FKS partitions,
soft currents, integrated counterterms and MINT remain in use with the
massive on-shell prescription and numerical checks above.

For a photon of energy fraction $\xi=2E_\gamma/\sqrt{s}$ the daughter
pair has invariant mass squared $s'=s(1-\xi)$. We keep the Born direction
of the first daughter in the rest frame of the pair and boost the two
daughters against the photon. Write
$\beta(s)=\sqrt{(1-(m_3+m_4)^2/s)(1-(m_3-m_4)^2/s)}$.
The three-body phase volume is
$$
 d\Phi_3 = d\Phi_2(s)\,\frac{s}{(4\pi)^3}
 \frac{\beta(s')}{\beta(s)}\,\xi\,d\xi\,d\cos\theta\,d\phi .
$$
The soft counterevent is exactly the original Born point. The generator
supplies the ratio of phase volumes without the factor of $\xi$, which
MadFKS already includes. The polar axis is the radiating beam.
A logarithmic change of variables resolves its small mass scale.
The real matrix element is evaluated with all emitting legs coherently,
irrespective of which FKS sector supplied the phase-space map.

Run `python3 -B "$d/ew-isr-check.py"` for the independent phase-volume
test. It checks fixed beams, momentum conservation, all mass shells and
the soft limit on 40,320 pairs of real and counterevents, with both
beam directions and equal, unequal and vanishing final masses. The
largest relative difference in the phase volume against a direct
integration in the pair invariant mass squared was $5.9\times10^{-10}$.
This check uses identical technical cuts on both integrations.
This part of the test concerns the phase-space map alone. A matched cross section also needs
the native pole checks, soft tests and separate host calculations.

## Massive soft products

MG5_aMC 3.8.1 sets a scalar product with magnitude below $10^{-6}$ GeV$^2$
to zero in its generic `dot` routine. That threshold exceeds the squared
electron mass in this model. In the private soft subtraction only we use
the on-shell identity
$$
 2a\cdot b=t m_a^2+\frac{m_b^2+
       |\boldsymbol b-t\boldsymbol a|^2}{t},\qquad t=E_b/E_a .
$$
It follows by expanding the spatial square and using each mass shell.
It preserves the electron self term and avoids subtracting nearly equal
energies for collinear radiation. The ISR check also compares this kernel
in both argument orders with an independent angular expression down to
exact collinearity. The standard external masses and cuts are unchanged.

## External shells in the pole check

The native check draws the Born directions with RAMBO. For two daughters
there is no independent energy variable. At a fixed direction we set
$E_3=(s+m_3^2-m_4^2)/(2\sqrt{s})$, $E_4=\sqrt{s}-E_3$, and use equal and
opposite spatial momenta with magnitude $\sqrt{E_3^2-m_3^2}$. This keeps
the sampled direction and uses the same seed. The projections concern
the pole-test driver only. MadLoop can pass its internal stability
tests even if the input kinematics have crossed the threshold between
an on-shell and off-shell integral. Increasing the loop precision
alone cannot fix an off-shell argument supplied at the outset.

The [saved failures](ew-pole-replay.tsv) show the original and projected
values of the two daughter momenta in GeV, the return codes, estimated
accuracies and the two independent single poles. We observed a failure
at the second of 20 directions (seed 32, 500 GeV, scale 250 GeV) for 21
distinct channels. For each channel we repeated the same 20 directions
in a private copy. All 420 comparisons then passed at the original
$10^{-5}$ tolerance. On the 21 problematic directions the largest
relative discrepancy in the single pole was $1.19\times10^{-13}$.
Run `python3 -B "$d/ew-pole-replay.py" /path/to/export` on an original
failed export or on its mass-shell projected successor to compare the
unprojected and projected checks. The driver preserves the physics
model and the angular data.

## Standalone replay

To check a completed matching export at the three independent fixed
points, replace the path below by the actual export path.

~~~sh
python3 -B "$d/ew-point.py" --qp --order QED /path/to/export
~~~

The replay builds in a temporary directory and compares the native
spin-averaged Born, single pole and finite interference to the
standalone MadLoop records for the same crossing. For explicit QCD
use `--order QCD` only on the corresponding massive EWR2 export.
The routine uses the original standalone observations only for the
comparison. The pole driver and the matrix elements are run anew.


## Four external quarks

The [four-quark point check](four-point.py) reads a completed work
directory generated by [four-fks.py](four-fks.py). For example, after
running index 9, use

~~~sh
python3 -B "$d/four-point.py" --qp "$WORK/ref9"
~~~

The native driver supplies the sum over the Born powers, the single
pole and finite coefficient at each virtual coupling order, and the
full finite interference. The independent [reference](../../checks/quark-pair-madloop/)
uses two directions at 500 and 800 GeV, each at $M_Z$ and $2M_Z$.
The shift coefficients use $M_Z$ as their reference scale. The
finite logarithm therefore has argument $\mu^2/M_Z^2$. Check the
absolute native scale in GeV and the dimensionless variation separately.
The comparison reports absolute differences divided by the Born square.
The charged currents have two orders, and the remaining families have
four. The [gluon dijet comparison](elastic.md) has its own measurement
and initial-state factorization.
