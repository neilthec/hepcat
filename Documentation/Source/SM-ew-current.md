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
ctest --test-dir "$b" -R '^sm_ew_current' --output-on-failure
```

The first example reports the Born square and the three Laurent
coefficients of twice the real part of the tree times the conjugate
virtual amplitude. The three parent polarizations are averaged. Daughter
colors and helicities are summed. Couplings are included, phase space
and real photons are excluded. The common factor removed from the loop
is \((4\pi)^\epsilon/\Gamma(1-\epsilon)\). All four columns have units
of GeV squared. The last column is the largest absolute UV pole in a
dimensionless chiral coefficient.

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
A massive external fermion would need additional spinor structures and
different infrared integrals. The evaluator rejects that input.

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
remain until the real decay is included. The charged result is virtual only.

The [Z references](../../tests/checks/neutral-madloop/) include each
chirality and the spin sum. The [W references](../../tests/checks/charged-madloop/)
include leptons and quarks. The references are used only in tests. A
nonzero interference checks the real projection of the virtual coefficient.
It cannot independently establish the absorptive part.
