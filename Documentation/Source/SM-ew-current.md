# Electroweak corrections to light fermion currents

A useful check on the weak interaction is to compare Z decay into
down quarks with Z decay into bottom quarks. Set both external masses
to zero. The Born amplitudes are then the same, but the bottom current
can turn into a massive top on either side of a W. The weak correction
can distinguish them. Only the left-handed coefficient changes.

## Run the calculation

From the repository root, with the [C++ prerequisites](../../csource/README.md)
installed, run

```sh
b=tests/results/currents
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" -j2 --target hepcat-sm-loop hepcat-loop-formulas test_sm_ew_current
"$b/hepcat-sm-loop" models currents
"$b/hepcat-loop-formulas" models sm Z.b.L.vertex latex
"$b/hepcat-loop-formulas" models sm W-.ne.e.ct mathematica
"$b/hepcat-loop-formulas" models sm photon.W-.u.d.square latex
"$b/hepcat-loop-formulas" models sm photon.W-.ne.e.finite mathematica
ctest --test-dir "$b" -R '^sm_ew_current' --output-on-failure
```

The first example reports the Born square and the three Laurent
coefficients of twice the real part of the tree times the conjugate
virtual amplitude. The three parent polarizations are averaged. Daughter
colors and helicities are summed. Couplings are included, phase space
and real photons are excluded. The common factor removed from the loop
is \((4\pi)^\epsilon/\Gamma(1-\epsilon)\). All four columns have units
of GeV squared. The UV column gives the largest absolute pole in a
dimensionless chiral coefficient. The last column is the inclusive
electroweak partial width in GeV and includes real photons.

## Construct first, then specify the parameters

Include `sm_ew_current.hpp` and `model.hpp` and link `hepcat_sm_loop`.
The elementary model supplies the three-point spinor products.
Use particle names for both fermions. In `ne,e,W-` the second end is
conjugated internally. The all-incoming list is `ne,E,W-`, corresponding
to the physical decay of a positive W after crossing and conjugation.

```cpp
using namespace hepcat::sm_loop;
hepcat::model sm("models",1,"SM",4);
auto z = sew_neutral_current(sm,"b");
auto w = sew_charged_current(sm,"ne","e","W-");
std::cout << z.left.counterterm.latex() << '\n';
std::cout << w.vertex.mathematica() << '\n';

ew_inputs in;
in.masses.fill(0);
in.masses[0] = 173;
in.mw = 80.419L;
auto zb = evaluate_neutral_current(z,sm,in);
auto we = evaluate_charged_current(w,sm,in);
std::cout << zb.left.weak.uv << ' ' << zb.inclusive_width << '\n';
std::cout << we.double_pole << ' ' << we.single_pole << ' ' << we.finite << '\n';
```

Supply the same model at both steps. External fermions must have zero mass.
Only the top is massive in the comparison. There is no generation mixing.
Use on-shell parents, real masses, zero widths and the charge prescription
of [the sewn two-point functions](SM-ew.md). No QCD term is included.
For a charged fermion of nonzero mass, use the separate
[massive electroweak currents](SM-massive-current.md). They retain both
momentum insertions and the massive soft integral.

## What is projected?

Let \(p^2=q^2=0\), \(s=(p-q)^2\), and write \(a\) for a transverse
polarization dyad. After integration there is a single spinor product
per chirality. The coefficient of \(\langle q|a|p]\), or of its other
chirality, can be calculated before evaluating any spinors numerically.
Move \(q\) to the left and \(p\) to the right using the adjugate identity.
The two ends kill the adjacent external momenta. The remaining average is

\[
 (a,k)\langle q|k|p]\ \longrightarrow\
 \frac{k^2+4(p,k)(q,k)/s}{D-2}\langle q|a|p].
\]

The planner places the parent either between two fermions or between
two vectors. For an internal fermion pair, two mass insertions select
the opposite chiral coupling of the parent. For an internal vector pair
the spin sum on each massive link retains its longitudinal part.
Cancel inverse denominators only after this contraction. The symbolic
triangle `LoopC0[0,s,0,u,v,w]` uses the squared masses on \(k,k-p,k-q\).
The first two-point moment `LoopB1` uses the parameter of the second
line. `D` means \(4-2\epsilon\), `LoopS` is the squared parent mass
and `LoopTimelikeLog` means \(\log(\mu^2/s)+i\pi\). A scaleless pair
has opposite UV and IR poles. Keeping both permits a separate UV test.

For the neutral current request `Z.b.L` or `Z.b.R` followed by `.tree`,
`.vertex` or `.ct`. The weak counterterm includes neutral mixing and
both fermion fields. The electromagnetic term includes its own fermion
fields. Its double pole, single pole and finite term are `.double`,
`.single` and `.photon`. The neutral inclusive width adds real
photons analytically for an unrestricted decay. In the charged current
use `W-.ne.e` followed by `.tree`, `.vertex` or `.ct`. The charged
vertex includes the mixed photon and W triangle. Its infrared poles
cancel against the real decay.

## Real and virtual corrections together

For an unrestricted inclusive decay use `inclusive_width`. It includes
the Born term, electroweak virtual interference and one real photon
integrated over all energies and directions. The `real` member contains
the two poles and finite part of the integrated squared amplitude, before
division by \(16\pi M\). Check `x.single_pole + x.real.single_pole` and
`x.double_pole + x.real.double_pole` for each result `x`. Neither pole
should remain. No QCD correction is added.

```cpp
auto photon = sew_radiative_current(sm,"u","d","W-");
auto s = in.mw*in.mw;
std::cout << photon.square.latex() << '\n';
std::cout << radiative_square(photon,sm,in,.4L*s,.2L*s) << '\n';
auto real = integrate_photon(photon,sm,in);
```

The last two arguments of `radiative_square` are \(s_{13},s_{23}\) in
GeV squared, with the photon labeled 3. Use positive invariants in the
physical decay region. With \(Q_1,Q_2\) the charges of the fields before
conjugating the second leg, emission from the parent and both daughters
gives the common amplitude factor

\[
 e\frac{Q_1 s_{23}+Q_2 s_{13}}{s_{13}+s_{23}} .
\]

This follows by contracting the three terms in the charged-vector
interaction with the massless fermion pair. They give the difference
of the two daughter emission numerators. Thus the factor multiplies
the radiation from a neutral current with equal unit charges on the
fermion line. For up and down quarks it vanishes at \(s_{13}=2s_{23}\).
See [Brown, Kowalski and Brodsky](https://doi.org/10.1103/PhysRevD.28.624)
for radiation zeros. Two points in the [MadGraph comparison](../../tests/checks/radiative-madgraph/)
are exactly on this line. Another two points test the shape on either side.

For \(t=s_{13}/(s_{13}+s_{23})\) the squared charge factor averaged
over \(t\) and \(1-t\), divided by \(e^2\), is
\((Q_1^2+Q_2^2)/2-(Q_1-Q_2)^2t(1-t)\).
In the second part the angular weight cancels both collinear poles.
The additional soft contribution gives \(1/\epsilon+11/3\) in units of
\(B\alpha(Q_1-Q_2)^2/(2\pi)\) before the scale expansion. The test
evaluates the dimensionally regulated Euler integrals at six negative
epsilon values to check the finite part independently. The comparison
of the two matrix elements with external generators is separate from
this integration check. For a photon energy cut or a tagged photon
observable the full inclusive integral is inappropriate.

The [Z references](../../tests/checks/neutral-madloop/) include each
chirality and the spin sum. The [W references](../../tests/checks/charged-madloop/)
include leptons and quarks. The references are used only in tests. A
nonzero interference checks the real projection of the virtual coefficient.
It cannot independently establish the absorptive part.
