# From a one-loop spinor product to a formula and numerical code

Choose the process before specifying the external momenta or couplings.
For both incoming and outgoing masses, see the
[photonic helicity amplitudes](SM-pair-virtual.md),
[closed fermion loops](SM-pair-closed.md) and
[massive weak exchanges](SM-pair-weak-box.md). The selector
`weak.e.t.-+-+.total` retains terms with two, three and four denominators.
Use `weakbox.e.t.-+-+.loop` for the four-denominator projection alone.
Use `vertex.e.t.-+-+.continued` for [weak vertices with two internal fermions](SM-pair-weak-vertex.md)
including the finite change from the angular contraction.
Use `bosonvertex.e.t.-+-+.continued` when the [neutral exchange attaches
to the two bosons](SM-pair-boson-vertex.md).
For massless beams and massive final particles, see
[the top-pair formulas](SM-massive-pair.md#symbolic-helicity-amplitudes).
For the two open currents and the loops joining them, see the
[four-fermion examples](SM-four-fermion.md#inspect-the-expression).
Run these examples from the repository root. They need the native build
prerequisites in the [C++ guide](../../csource/README.md).

```sh
b=tests/results/formulas
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release
cmake --build "$b" --target hepcat-loop-formulas -j2
f="$b/hepcat-loop-formulas"
"$f" models qed F2 latex
"$f" models qed eEA mathematica > "$b/vertex.wl"
"$f" models qed AAAA cpp > "$b/qed4.hpp"
"$f" models sm e.L latex
"$f" models sm Z.b.L.vertex latex
"$f" models sm W-.ne.e.ct mathematica
"$f" models sm massive.W+.b.t.R.momentum mathematica > "$b/top.wl"
"$f" models sm massive.Z.b.b.L.ct latex
"$f" models sm jets.open latex
"$f" models sm beam.gq.ii plain
"$f" models sm hhh.t latex
"$f" models sm hhhh.ct mathematica > "$b/counterterm.wl"
"$f" models sm hhhh cpp > "$b/higgs4.hpp"
```

The [driver](../../tests/One-loop-formulas.cpp) illustrates the library
calls. The calculations use the constructive models. The signed Feynman
and MadLoop references occur only in comparison programs.

The [light-fermion currents](SM-ew-current.md) use separate tree, vertex
and counterterm expressions. For radiative decay choose `photon.W-.u.d`
or `photon.Z.e.e` with `.square` for the real matrix element squared and
`.double`, `.single` or `.finite` for its integrated coefficients.
For [massive currents](SM-massive-current.md) specify both fermion
labels and the chiral end. The separate diagonal photon and radiative
square can also be exported.
For [three jets](SM-three-jet.md) choose
`jets.tree`, `jets.open` or `jets.axial`. For [incoming partons](SM-initial.md)
choose `beam.qq`, `beam.qg`, `beam.gq` or `beam.gg` followed by
`.ii` or `.if` for local subtraction with an initial or final spectator.
Use `.regular`, `.plus` and `.delta` for the three parts of the splitting
distribution. A beam label lists the real flavor first.

## Printing a large amplitude

The one-loop formula driver automatically uses compact LaTeX for large
coefficients. It tests the size before printing, since ordinary source
line breaks leave TeX with one long math list. The direct C++ method
`latex()` still gives the expanded expression. The choice of typesetting
leaves the numerical amplitude and the Mathematica export unchanged.

The same spinor product or loop integral can enter many terms. To write
each repeated expression once, use the compact methods of
[`amp_expression`](../../csource/amp_expression.hpp). They leave the
algebra and the ordinary printers unchanged. For example, for a
longitudinal W pair, use

```cpp
#include "model.hpp"
#include "sm_ww_virtual.hpp"

const hepcat::model sm("models", 1, "SM", 4);
const auto a = hepcat::sm_loop::sew_ww_virtual(sm, "e", {-1, 1, 0, 0}).loop;
const auto text = a.plain_text_compact();
const auto tex = a.latex_compact();
const auto wl = a.mathematica_compact();
```

The `wwvirtual` selector uses these methods automatically. For example,

```sh
"$f" models sm wwvirtual.e.-+00.loop mathematica > "$b/ww.wl"
```

Read the plain and LaTeX definitions from top to bottom. Each line may
use earlier definitions. With definitions, the LaTeX output supplies
rows for an `amsmath` `align*` environment. A short expression with no
definitions remains a single formula. A long sum or product can exceed
TeX's memory limit within one row. The compact LaTeX printer groups
consecutive terms or factors in auxiliary definitions, in the original
order, even when no term repeats. This also applies to sums inside a
coefficient. The groups limit the size of each arithmetic expression.
For a manuscript, choose line breaks to fit the page.

Mathematica evaluates the local assignments inside a single `Module`
and returns the usual `{massRules, expression}`. This preserves the
external mass rules and any internal shell conditions. Pass `false`
to `mathematica_compact` for the expression alone. The temporary names
belong to the calculation. They do not assign values to notebook
symbols. This notation assumes ordinary algebraic functions without
side effects.

The [native test](../../tests/checks/compact.cpp) expands the
definitions in order and compares the result with the ordinary
Mathematica output. For a separate test in a Wolfram kernel, run

```sh
cmake --build "$b" --target test_compact
ctest --test-dir "$b" -R '^compact$' --output-on-failure
WolframKernel -script tests/checks/compact.wls "$b/test_compact"
```

## QED with one massive charged species

The small [two-point and vertex formulas](QED-loop-symbolic.md) are useful
starting points. `A`, `B` and `Pi` print the on-shell subtracted functions
of the invariant `LoopS`. `delta2` and `delta3` print the residue
subtractions. `F1` denotes the correction \(F_1-1\) and `F2` denotes
\(F_2\). Both are densities on the parameter triangle. For example the
latter gives

\[
 F_2(s)=\frac{e^2}{4\pi^2}\int_0^1dx_1\int_0^{1-x_1}dx_2\,
 \frac{m^2x_3(1-x_3)}
 {m^2(1-x_3)^2+x_3\lambda^2-sx_1x_2-i0},\qquad x_3=1-x_1-x_2 .
\]

For arbitrary external ends use `qed_loop_formula.hpp` and link
`hepcat_qed_loop`. The list uses all-incoming e, E and A. Photon
polarizations remain free, so one formula covers all helicities.

```cpp
using namespace hepcat::qed_loop;
loop_formula f({leg::electron,leg::positron,leg::photon});
auto first = f.cycle_expression(0);
std::cout << first.plain_text() << '\n';
std::ofstream wl("vertex.wl"), header("vertex.hpp");
wl << f.mathematica();
f.write_cpp(header);
```

The exact transfer acts on a pair of two-component columns or rows.
Like ends give the mass and unlike ends give a momentum dyad or its
adjugate. At each step we retain the coefficients of all monomials
in the four entries of the loop dyad. Each application of
\(T=\partial_{11}\partial_{22}-\partial_{12}\partial_{21}\) performs
one angular contraction. The external waves, hard denominators, masses
and all tree attachments are still symbolic. The radial integral gives
powers of the scalar denominator or a logarithm. Vertex and four-photon
subtractions travel with the corresponding integral.

`f.latex()` returns equations for use inside an `align*` environment
with `amsmath` and `\allowdisplaybreaks`. The full exports name repeated
subexpressions. A long sum can be explored one cycle at a time. The
number of terms grows quickly with multiplicity. For numerical use alone
the [streaming approach](QED-one-loop.md) avoids storing the full formula.

The generated C++ function is `hepcat::qed_loop::qed_eEA(engine,states)`.
It returns a `prepared_loop`, as does `f.prepare(engine,states)`.
Set up `one_loop engine` with the elementary and four-point models and
the numerical parameters as in the [QED example](../../tests/QED-1-loop.cpp).
Then call `evaluate(order,deformation)`, check quadrature refinement and
treat thresholds explicitly. The [four-photon SPINAS example](../../tests/QED-loop-spinas.cpp)
builds a generated header and compares all 16 assignments to the separate
numerical contraction. It also tests the spinor phases after rotating the
scattering plane.

### Reading the Mathematica output

Start a Wolfram kernel in the repository root. Evaluate the first line
separately.

```wolfram
Get[FileNameJoin[{"source", "HEPCAT.wl"}]]
{massRules, correction} = Get["tests/results/formulas/vertex.wl"]
```

The ordinary HEPCAT mass rules precede the expression. Additional inert
loop heads live in the context `` HEPCATNative`Symbols` ``. The output can
be manipulated symbolically. To integrate it, specify the remaining
states, scalar functions and simplex measure. The [Wolfram check](../../tests/checks/qed-loop-formula.wl)
does this for the vertex with a time probe and no fitted parameters.
Pass the absolute path of the generated file in `HEPCAT_LOOP_FORMULA`
and run the script with `WolframKernel -script`.

| Object | Meaning |
|---|---|
| `LoopP[i,r,c]`, `LoopPolarization[i,r,c]` | Entries of \(p_i\) and its polarization dyad in row and column order, starting at 1. The upper left entry of \(p\) is \(p^0-p^3\). |
| `LoopWave[i,h,c]` | Component c of the angle or square end h, using the row or column of `external.wave`. |
| `LoopSimplex[n,f]` | \(\int_{x_i\geq0}\prod_{i=1}^n dx_i\,\delta(1-\sum_i x_i)f\), with `LoopX[i]` the local \(x_i\). Its volume is \(1/(n-1)!\). |
| `LoopRenA`, `LoopRenB`, `LoopRenPi` | Subtracted two-point functions of \(s,m,e,\lambda\), including \(e^2/(16\pi^2)\). |
| `LoopField[m,lambda]` | Finite on-shell electron field subtraction at \(\mu=m\) divided by \(e^2/(16\pi^2)\). |
| `LoopMu`, `LoopLambda`, `LoopPV` | Dimensional scale, photon regulator mass and optional heavy subtraction mass. |

The cycle calculation uses four-dimensional spin counting in dimensional
reduction, \(D=4-2\epsilon\) in the loop integral and a positive photon
mass on the cycle. The two-point API also provides conventional spin
counting and an independent Pauli-Villars comparison. The massless-photon
NLO code keeps dimensional infrared poles and adds real radiation with
its own subtraction. A single virtual amplitude with a photon mass cannot
be substituted directly into that integration.

## Standard Model

Use `ww.e.-+00.loop` to obtain the [closed fermion contribution](SM-ww-closed.md)
to W pair production with two longitudinal W bosons. Use
`ww.e.-+00.born` for the corresponding signed tree.

For [electroweak pair production](SM-pair-nlo.md) use
`ewpair.e.t.-+-+.loop` for a signed one-loop amplitude and
`radiation.e.t.total` for the real photon square. The linked
[SPINAS project](SM-pair-spinas.md) integrates both contributions
with the same masses and subtraction convention.

[Open fermion lines](SM-open-line.md) use the same output formats for
scalar, vector, axial and momentum coefficients. Specify the species,
optional partner, insertion and coefficient in that order. For instance
`b.Z.vector`, `b.h.scalar` and `b.t.W+.axialMomentum` select finite
coefficients. `b.Z.pole` selects the single infrared pole. Use
`real.vector` for the real spin sum, `gluon.beta0` for the coupling
coefficient, `gluon.split` for the local gluon kernel and `gluon.box`
for the equal-helicity primitive. The open-line example evaluates the
same symbolic coefficients to obtain inclusive widths.

Link `hepcat_sm_loop`. Start with model 1 and diagonal quark mixing.
The three APIs below serve different purposes.

* [Fermion two-point amplitudes](SM-fermion-loops.md) use `sew_fermion`.
  Select the species followed by `.L`, `.R`, `.S`, `.mass`, `.ZL` or `.ZR`.
  [Counterterm insertions](SM-counterterms.md) differentiate the tree at
  fixed external spinors before applying the external field variations.
* `sm_boson_formula.hpp` exposes proper loop products with open Higgs,
  photon, Z and charged W ends. A quark loop can also carry the coefficient
  of the color delta for two external gluons. `boson_formula(sm,{"h","A.+","A.+"},ew_sector::bosons,"W+")`
  selects the W contribution. `uv()` and `finite()` retain the two
  [scalar parameter integrals](Loop-symbolic-integral.md). Add an index
  starting at zero to examine one product. `evaluate` substitutes the
  external dyads into the exact polynomial and integrates the moments
  at `ew_inputs.scale`. The numerical route `boson_loops::proper` contracts
  the same products after supplying external states. Use a finite
  infrared-safe configuration. These proper contributions do not include
  exchange corrections or counterterms.
* `sm_higgs_formula.hpp` provides the connected amplitudes with three or
  four external Higgs particles. `tree()`, `bare()`, `counterterm()` and
  `contribution("t")` expose the separate terms. Keep the spin dimension
  `D` until its \(-2\epsilon\) contribution has multiplied any poles.
  `LoopB0`, `LoopC0` and `LoopD0` take ordered invariants followed by
  squared masses. The box invariants are the four neighboring squares
  followed by the two diagonals. `DeltaV` is the fractional change of
  the vacuum expectation value. Include the Higgs two-point insertion
  on each exchange and both end corrections. These are already in `bare()`.

The [Higgs SPINAS driver](../../tests/SM-hhhh-spinas.cpp) shows the complete
sequence from `write_cpp` to the signed complex comparison. Its optional
COLLIER backend computes scalar integrals for equal positive internal
masses. The [reference generation](../../tests/checks/fermion-madloop/README.md)
is separate. At a zero Gram determinant a generic reduction may be singular.
Use a separate limit or a converged direct integral there.

A complete renormalized SM scattering program for arbitrary external
states still requires the other composite branches, external fermion
products, internal gluon color sums, a prescription for anomalous chiral
traces and general infrared subtraction. Enumerating the cycles alone
does not supply those results.

## Inspect inverse factors

For a symbolic coefficient, replace the print format with `denominators`.
For instance, run this command with the executable from the build directory.

~~~sh
hepcat-loop-formulas models sm hhhh.loop denominators
~~~

The two columns are the exponent and its base in the original HEPCAT
expression. Each distinct negative power occurs once, before the printers
abbreviate repeated factors. An empty report is possible for a polynomial.
The traversal includes integral arguments. It lists model normalizations,
external spinor normalizations, and regulator poles as well as propagators.
It cannot classify an arbitrary pole as physical by inspection.

In this example the only inverse factors involving scattering invariants
are powers of the three Higgs exchange denominators. The first moments
of a triangle and the second moment of a bubble are evaluated directly.
See the [forward scattering checks](SM-four-Higgs.md) and the
[full inventory command](../../tests/SM-1-loop-inventory/README.md).

For the complete model-1 table, use `audit-denominators.py` followed
by `check-angular-poles.py` as shown in the inventory instructions.
The latter compares the zero of each angular factor with the allowed
exchange shells for the external particles. It varies the masses to
distinguish poles that nearly coincide at the nominal masses. The
test does not establish the residues or classify angle-independent
factors.
