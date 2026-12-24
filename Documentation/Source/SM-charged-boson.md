# Boson scattering into a charged W pair

The SM one-loop calculation uses the masses and couplings of model 1, zero
widths and on-shell subtractions. It keeps both photon and Z mixing terms
and the absorptive parts. Choose one of `AAW+W-`, `AZW+W-`, `AhW+W-`,
`ZZW+W-`, `ZhW+W-`, `hhW+W-` and `W+W-W+W-`. The angle is that of the
outgoing positive particle relative to the first beam.

## Make a symbolic amplitude

From the checkout root with the [one-loop build](SM-one-loop.md)
in `$b` use

~~~sh
"$b/hepcat-loop-formulas" models sm chargedboson.AZW+W-.xLtt.loop latex
"$b/hepcat-loop-formulas" models sm chargedboson.AZW+W-.xLtt.loop mathematica
~~~

In C++ include `sm_charged_boson.hpp` and use

~~~cpp
const auto result = hepcat::sm_loop::sew_charged_bosons(sm,"AZW+W-","xLtt");
~~~

The four spin labels select the two beams and the two outgoing W bosons.
Use x and y for transverse incident particles, t and y for transverse
outgoing particles, L for a longitudinal polarization and h for the scalar.
The angle lies in the xz plane. The expression keeps the spin integral
and local variation symbols until evaluation. The component selectors are

* `born` for the tree amplitude.
* `cycle` for the four elementary ends, including adjacent contacts.
* `joined` for the corrected three-point products joined at either end.
* `insertion` for the two-point terms between two tree products.
* `local` for the coupling shifts, contact shifts and external residues.
* `loop` for the sum of the last four contributions.
* `expanded` to expose the spin polynomials inside the sewn products.

For a massive link with $x=\det K$ and $w=M^2$, let $A$ contract
the two ends directly and $B$ contract each end with $K$. Include
the same coupling factors in both. The tree product and the two-point
insertion use
$$
 T=\frac{A-B/w}{x-w},\qquad
 I=-(\Pi_T-\delta w)\frac{T+B/w^2}{x-w}
    +\frac{B}{w^2}H .
$$
Here $\Pi_\parallel=\Pi_T-xH$. The radial integrals supply $H$
directly, so the formula stays regular at $x=0$ for massive exchange.
The photon still has its physical $1/x$ pole. Its conserved ends
remove the longitudinal term.

With a Higgs end, a cyclic choice of the first cut places a
scalar spin at the cut when possible, reducing the intermediate rank.

## Generate and check the numerical code

With a COLLIER build (`HEPCAT_SM_PAIR=ON`) run

~~~sh
d=tests/results/w-pairs
"$b/hepcat-sm-loop" models charged-boson --spinas "$d"
cmake -S "$d" -B "$d/build" -DHEPCAT_BUILD="$PWD/$b" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$d/build" --parallel 2
"$d/build/pair-run" models
ctest --test-dir "$b" -R '^sm_charged_boson(_formula|_spinas)?$' --output-on-failure
~~~

The output includes 306 Born and 306 virtual expressions in each of LaTeX
and Wolfram Language. The SPINAS client uses the HEPCAT integral evaluator
and rotates the coefficients into physical helicities. The incident and
outgoing helicities are doubled. At a nonsingular scattering point above
both thresholds, use `charged_boson_project::process p(sm,"AZW+W-",500,-0.4)`
and `p.amp({2,0,2,-2})`. The result gives the Born term, the complex
finite term and the single infrared pole. The average includes the sum over
the two outgoing spins and divides by the incident spin count. No symmetry
weight, flux or real radiation is included.

The [Feynman reference](../../tests/checks/charged-boson-reference/) tests
the signed amplitude. The [MadLoop reference](../../tests/checks/charged-boson-madloop/)
checks the Born square and the pole and finite coefficients of twice the
complex interference. The raw and converted imaginary parts remain available.
The conversion affects longitudinal exchange on an external photon or Z.
It leaves the real interference unchanged. Replacing a photon spinor matrix
by its momentum is a separate diagnostic. For a W treated at its real
mass, keep the raw residual and the result including the imaginary part
of the internal W pole variation. This variation is used only for the
momentum replacement. The physical helicity comparison uses zero widths.

## Cross a W into the incident state

The symbolic constructor and the charged-boson SPINAS client also accept
the four physical particles in order, including the signs of the W bosons.
The first two particles are incident. The angle is between the first and
third particles. To compute $\gamma W^+\to W^+ Z$ use

~~~cpp
const auto f = hepcat::sm_loop::sew_charged_bosons(sm,"AW+W+Z","xLty");
const auto wl = f.loop.mathematica();
const auto tex = f.loop.latex();
~~~

For the same process at $\sqrt{s}=500$ GeV, include the generated
`charged_boson.hpp` and use

~~~cpp
charged_boson_project::process p(sm,"AW+W+Z",500,-0.4);
const auto v = p.amp({2,0,2,-2});
const auto average = p.average();
~~~

The external spinors, polarization bases and momenta are constructed in
the requested physical frame. Crossing an outgoing W changes its charge
in the all-incoming list. We reorder the resulting ends for sewing,
including the pair invariants. In this example the invariant of the
two neutral particles becomes $(p_1-p_4)^2$ in physical momenta.
The spin average divides by six. For the inverse process $W^+W^-\to
\gamma\gamma$ use `W+W-AA`, with nine initial spin states.
The client omits the final identical-particle factor.

To request this same order from the ordinary model-1 constructor,
use all-incoming labels. With the HEPCAT executable in `build`, run

~~~sh
build/hepcat-loop models A W+ W- Z --require-crossing --format latex \
    --spinas tests/results/AW-WZ
~~~

The first two labels specify the incident particles. The other two
labels give the crossed charges. The command prints a symbolic
projection and writes a complete spin-resolved client. Check the
physical order printed in `integration.json` before integrating.

The [direct comparison](../../tests/SM-1-loop-inventory/scattering/w-transfer/)
generates a separate MadLoop process for each physical reaction. This
tests the virtual coefficients. An infrared-finite cross section also
requires the matching real emission and integrated subtraction.
