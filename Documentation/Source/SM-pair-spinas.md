# SPINAS output for charged-pair production

The default example is $e^-e^+\to t\bar t$ with and without a resolved
photon. It keeps both fermion masses and uses the electroweak inputs of
model 1. The exchanged particles have zero widths, and the outgoing
fermions are stable. The stand-alone build evaluates the Born and
resolved real matrix elements. Linking the same project to HEPCAT
adds the virtual corrections and integrated rates. Use `--ew` for the
complete electroweak virtual interference at one angle and `--ew-rate`
for the [electroweak cross section](SM-pair-nlo.md) including real photon emission. With
`--with-closed` the linked program also evaluates the closed-fermion
correction to neutral exchange. Use `--weak` for the combined weak
correction at fixed kinematics, including the closed fermion loops.
Use `--weak-products` to examine weak
exchange between the two fermion lines at a single angle. To retain only
the part with all four denominators, use `--weak-boxes`. The option
`--weak-vertices` examines the weak correction with two internal fermions
on either line. Use `--boson-vertices` for corrections with two massive
bosons and one internal fermion.

## Generate and run the example

Run from the repository root. Set `SPINAS_ROOT` to the SPINAS source
directory. The default project requires a C++17 compiler, CMake, the
SPINAS core and the HEPCAT kernel headers. It has no numerical dependency
on a HEPCAT library, Fortran, COLLIER, MadGraph or a model file. The
generator reads the model once and writes the masses and chiral couplings
into `pair.hpp`. Regenerate the project when changing model inputs.

```sh
b=tests/results/ew-pair
p=tests/results/spinas-output/charged-pair
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release
cmake --build "$b" --target hepcat-sm-loop -j2
"$b/hepcat-sm-loop" models pairs --spinas "$p"
cmake -S "$p" -B "$p/build" -DHEPCAT_ROOT="$PWD" \
    -DSPINAS_ROOT="$SPINAS_ROOT" -DCMAKE_BUILD_TYPE=Release
cmake --build "$p/build" -j2
"$p/build/pair-run" 500 0.3
```

The arguments are the center-of-mass energy in GeV and the cosine of the
angle from the incident electron to the outgoing top for the two-body event.
The program also evaluates a separate three-body event. At 500 GeV and
a cosine of 0.3, the default inputs $m_e=0.0005$ GeV and $m_t=172.5$ GeV
give a Born square of $0.0302395001110$. For the real example below, the
coherent square is $3.01905724570\times 10^{-5}$ GeV$^{-2}$.

```cpp
#include "pair.hpp"

pair_project::pair p;
const ldouble s=500*500;
p.set_kinematics(s,0.3L);
const auto born=p.amp2();
const ldouble x=(s-4*p.mass()*p.mass())/8;
const auto photon=p.radiation(s,x,x,0.2L,0.7L);
const auto real=photon.total;
```

The class derives from `spinas::process`. With physical positive-energy
momenta in the order $e^-, e^+, t, \bar t, \gamma$, use
`p.set_momenta(a,b,q,r)` and `p.amp2()` for the two-body event or
`p.real_amp2(a,b,q,r,k)` for the three-body event. Each momentum is an
array of four `ldouble` values, energy first. Each result sums final spins
and colors and averages the incident spins. It contains no phase space
or flux factor.

The equivalent invariant call `p.radiation(s,x,y,z,phi)` uses
$x=2q\cdot k$, $y=2r\cdot k$ and the direction of the incident electron.
In the center-of-mass frame the photon defines the positive $z$ axis and
the top has positive transverse momentum along $x$. The last two
arguments are the polar cosine and azimuth in radians of the electron.
The result exposes `initial`, `final`, `interference` and `total`.
The kernel adds the emission amplitudes before squaring. In particular,
`total` includes the interference, which can be negative.

For narrow beam cones, `p.radiation_at_angle(s,x,y,z,sine,phi)` accepts
the sine as well as the cosine. This retains the small transverse component
when the cosine has rounded to $1$ or $-1$. The momentum interface obtains
the sine from the SPINAS products with the photon. Soft radiation still
requires an energy resolution or an infrared subtraction when integrating.

For other distinct fermion pairs produced by neutral exchange, use
the C++ generator with the elementary model and its inputs.

```cpp
#include "model.hpp"
#include "sm_pair_spinas.hpp"

hepcat::model sm("models",1,"SM",4);
auto in=hepcat::sm_loop::model_ew_inputs(sm);
hepcat::sm_loop::write_pair_spinas(sm,"e","t",output_directory,in);
```

## Add the photonic correction at the same masses

Use the same generated project and configure a second build with
`HEPCAT_BUILD`. The extra physics is a single virtual photon dressing
the two charged fermion lines, including a photon joining them, together
with the corresponding real emission. The hard exchange can be a photon,
a $Z$ or a Higgs. The result excludes vacuum polarization, purely weak
loops and strong corrections. Both the incident and final masses enter
the calculation, including the terms proportional to the fermion masses
in the Higgs coupling.

Set `COLLIER_ROOT` to the installation or build directory of
[COLLIER](SM-pair-integrals.md). Use the same Fortran compiler that built
the library. The generated project reads the HEPCAT build settings from
its CMake cache.

```sh
v=tests/results/ew-pair-photonic
cmake -S csource -B "$v" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
    -DHEPCAT_SM_PAIR=ON -DCOLLIER_ROOT="$COLLIER_ROOT" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$v" --target hepcat-sm-loop -j2
cmake -S "$p" -B "$p/photonic" -DHEPCAT_BUILD="$PWD/$v" \
    -DSPINAS_ROOT="$SPINAS_ROOT" -DCMAKE_BUILD_TYPE=Release
cmake --build "$p/photonic" -j2
"$p/photonic/pair-run" 500 0.3 32
```

The last argument here is the integration order. A fourth argument can
set the scale $\mu$ in GeV. By default, the program uses the scale saved
in the export. The angle selects the two-body matrix element printed
before integration. It does not cut the total cross section.

```cpp
#include "pair_photonic.hpp"

pair_project::photonic process;
const long double s=500*500;
process.set_kinematics(s,0.3L);
const auto loop=process.virtual_result();
const auto& spin=loop.helicity({-1,1,-1,1});
const auto rate=process.integrate(s,32);
```

The linked class passes the saved masses and couplings to HEPCAT's
`evaluate_pair_virtual` and `integrate_photonic_pair`. The SPINAS Born
and resolved radiation methods are still available. Each signed spin
amplitude uses twice the physical helicities in the order $e^-,e^+,t,\bar t$.
`spin.initial` and `spin.final` dress one pair at a time.
`spin.interference` joins the two lines. Each has complex pole and finite
coefficients. The spin-averaged interference with the Born amplitude is
`loop.virt`. Its finite coefficient is also returned by `virtual_amp2()`.

The virtual and real cross sections separately contain soft poles.
The program prints the sum of their pole coefficients and gives the rate
`rate.inclusive` in GeV$^{-2}$, including the Born term. For a quadrature
check, increase the order and compare the **correction**
`rate.inclusive - rate.born`. Use `process.virtual_result(mu)` and
`process.integrate(s,order,mu)` to vary the scale consistently.

For a numerical check, the model 1 example at 500 GeV and order 32
gives $1.500558\times10^{-9}$ GeV$^{-2}$ at Born level and
$1.458907\times10^{-9}$ GeV$^{-2}$ with the photonic correction. The
individual finite terms, $+1.146170\times10^{-9}$ and
$-1.187821\times10^{-9}$ GeV$^{-2}$ at $\mu=M_Z$, are much larger than
their sum. This is why it is useful to inspect the correction itself.

## Combine the virtual correction and real emission

Use the project linked to HEPCAT above. The two commands below evaluate
different quantities for the same beam energy. The last argument of the
first command is a scattering cosine. The last argument of the second
command is a quadrature order.

```sh
"$p/photonic/pair-run" --ew models 500 0.3
"$p/photonic/pair-run" --ew-rate models 500 32
```

The first prints the spin-averaged electroweak virtual interference
$2\operatorname{Re}\overline{B^*V}$ before multiplying by the incident
flux or phase space. The photon on the open fermion lines contributes
an infrared pole. The second command integrates over the full angular
range, combines this virtual correction with the soft subtraction and
the resolved photon integral, and reports the NLO cross section in pb.
It also prints the residual poles. No real weak bosons, QCD correction
or decays of the outgoing fermions are included.

A hard photon can leave the outgoing fermion pair on the $Z$ or Higgs
pole. With the zero widths used here, the cross section then diverges.
For a final pair light enough to reach either pole, specify a lower
bound on the pair invariant mass. For example, in an exported bottom
project at 500 GeV, run `pair-run --ew-rate models 500 32 200`. This
selects $\sqrt{(p_b+p_{\bar b})^2}\geq 200$ GeV. It limits the real
photon energy to $(s-200^2)/(2\sqrt{s})$ in GeV. The program rejects
an interval that includes a zero-width pole. A minimum of zero uses
the physical pair threshold. For top production the physical
threshold already lies above both poles.

```cpp
#include "pair_closed.hpp"

hepcat::model sm("models",1,"SM",4);
pair_project::photonic_and_closed process(sm);
const long double s=500.L*500.L;
process.set_kinematics(s,0.3L);
const auto ew=process.ew_result();
const auto spin=ew.helicity({-1,1,-1,1});
const auto virtual_amplitude=spin.loop.finite;
const auto interference=ew.virt.finite;
const auto rate=process.integrate_ew(s,32);
const auto cross_section_pb=rate.inclusive*389379338.L;
```

The returned `spin.loop` is the complex virtual amplitude with
`double_pole`, `single_pole` and `finite` coefficients. The helicity
order and phase convention match the symbolic expression from
`hepcat::sm_loop::sew_pair_nlo(sm,"e","t",{-1,1,-1,1}).loop`.
The same event can be supplied with `set_momenta`. The linked class
uses the saved model inputs and the native pair integration library.
The SPINAS Born and resolved radiation methods remain available for
individual events.

Use `integrate_ew(s,order,min_pair_mass)` with $s$ in GeV$^2$ and
`min_pair_mass` in GeV. The C++ rate members have units of GeV$^{-2}$.
Integration leaves the saved event unchanged. The finite virtual
correction, `rate.virt.finite`, equals `rate.photonic.finite + rate.weak`.
The total, `rate.inclusive`, equals
`rate.born + rate.virt.finite + rate.real.finite`.

The weak contribution already contains the closed-fermion correction.
Adding `closed_correction(s)` to this rate would count it twice.
Use the inherited `virtual_result()` and `integrate(s,order)` only
when the photon contribution is wanted by itself. The separate
`--with-closed` option remains available to check the partial rate.

## Add the closed-fermion loops

A closed charged-fermion pair can dress the photon exchange, mix the
photon and $Z$, or contribute to the $Z$ and Higgs exchanges. The
neutral weak terms also receive neutrino contributions. Use the same
linked project to include these terms and their on-shell subtractions.

```sh
"$p/photonic/pair-run" --with-closed models 500 0.3 32
```

The extra argument `models` identifies the directory containing the SM
elementary interactions. The program checks the electroweak inputs, all
nine charged-fermion masses, the two external pairs' couplings and the
color and spin weight against the saved export. Even changing the mass
of a fermion absent from the external state can change a closed loop.
Regenerate the project if the inputs have changed. The combined
calculation uses the saved scale and the same masses on both sides.

```cpp
#include "pair_closed.hpp"

hepcat::model sm("models",1,"SM",4);
pair_project::photonic_and_closed process(sm);
const long double s=500*500;
process.set_kinematics(s,0.3L);

const auto closed=process.closed_result();
const auto spin=closed.helicity({-1,1,-1,1});
const auto rate=process.integrate_photonic_and_closed(s,32);
const auto sigma=rate.inclusive();
```

`spin.loop.finite` is the complex closed-fermion amplitude for these
helicities. `closed.loop.finite.real()` gives its spin-averaged
interference with the Born amplitude. Both results expose `photon`,
`mixing`, `weak`, `longitudinal` and `higgs` contributions separately.
For the integrated correction alone use `process.closed_correction(s)`.

The combined rate is `rate.photonic.inclusive + rate.closed` in
GeV$^{-2}$. Only the first term contains the Born rate. At this order the
two loop corrections each interfere with the same Born amplitude. There
is no product of two one-loop terms. The calculation covers the photonic
and closed-fermion sectors. Other weak corrections and QCD are outside
its scope. The inherited `process.integrate(s,order)` still gives the
Born plus photonic result by itself.

At 500 GeV with the same inputs, the closed-fermion contribution is
$+2.481814\times10^{-10}$ GeV$^{-2}$. Adding it to the Born plus
photonic rate gives $1.707089\times10^{-9}$ GeV$^{-2}$.

## Inspect the combined weak correction

Use the linked project at a single center-of-mass energy and angle.

```sh
"$p/photonic/pair-run" --weak models 500 0.3
```

The program evaluates the [weak correction](SM-pair-weak.md) with the
masses and scale from the export. Each row shows a contribution to
$2\operatorname{Re}\overline{B^*V}$, where $B$ is the coherent photon,
$Z$ and Higgs tree amplitude. The bar averages the incident spins and
sums the final spins and colors. The program gives the UV coefficient
and the finite part separately so you can inspect the cancellation in
the sum. The Born square is printed separately.

| Member | Contribution |
| --- | --- |
| `bosonic` | Bosonic two-point products and associated parameter shifts |
| `external` | Weak external field corrections and mass shifts in the Yukawa couplings |
| `boxes` | Two massive weak exchanges between the lines, including canceled denominators |
| `fermion_vertex` | Vertices with two internal fermions, including the angular shift |
| `boson_vertex` | Vertices with two internal bosons, including the angular shift |
| `closed` | Closed fermion loops and their subtractions |
| `loop` | Sum of these six contributions |

Use the same SPINAS object to read a specific helicity amplitude.

```cpp
#include "pair_closed.hpp"

hepcat::model sm("models",1,"SM",4);
pair_project::photonic_and_closed process(sm);
process.set_kinematics(500.L*500.L,0.3L);
const auto weak=process.weak_result();
const auto spin=weak.helicity({-1,1,-1,1});
const auto amplitude=spin.loop.finite;
const auto pole=spin.loop.uv;
const auto interference=weak.loop.finite.real();
```

The four signs specify twice the helicities of the incoming fermion,
incoming antifermion, outgoing fermion and outgoing antifermion. For
example, `spin.boxes.finite` is a signed complex amplitude before
interference. You can also use `set_momenta` with a two-body event.
To obtain the same helicity expression symbolically, use the model
directly in HEPCAT.

```cpp
#include "model.hpp"
#include "sm_pair_weak.hpp"

hepcat::model sm("models",1,"SM",4);
const auto exact=hepcat::sm_loop::sew_pair_weak(sm,"e","t",{-1,1,-1,1});
const auto latex=exact.loop.latex();
const auto mathematica=exact.loop.mathematica();
```

The weak sum already includes `closed_result()` once. Adding this
interference to another virtual correction that contains the same
closed loops would double count them. The `--weak` command has no
flux factor, phase-space integration, real emission or QCD correction.
It leaves `integrate_photonic_and_closed` unchanged. The next three
sections show how to examine individual terms of the same weak sum.

## Inspect weak exchange between the two fermion lines

For the same model and event, join the two fermion lines with two
massive neutral exchanges or with a charged pair. The charged
contribution uses the weak partner of each external fermion on its
internal link. In top production the outgoing line contains a bottom.
For bottom production it contains a top. This changes both the mass in
the integral and the spinor contractions.

```sh
"$p/photonic/pair-run" --weak-boxes models 500 0.3
"$p/photonic/pair-run" --weak-products models 500 0.3
```

The first command prints the Born square and the neutral and charged
interferences with all four denominators. The second includes the terms
that arise when a spinor contraction produces a factor $P^2-m^2$.
This factor cancels the corresponding internal fermion denominator.
The program prints the ultraviolet pole coefficient and the finite part
with neither, either or both fermion denominators canceled. Both commands
use the scale saved in the export, $\mu=M_Z$ for the default model. Each
total already includes its four-denominator term.

Use the linked project above with either momenta or invariants.

```cpp
#include "pair_closed.hpp"

hepcat::model sm("models",1,"SM",4);
pair_project::photonic_and_closed process(sm);
process.set_kinematics(500.L*500.L,0.3L);
const auto boxes=process.weak_boxes();
const auto four=boxes.loop.finite.real();

const auto products=process.weak_products();
const auto spin=products.helicity({-1,1,-1,1});
const auto pole=spin.loop.total.uv;
const auto amplitude=spin.loop.total.finite;
const auto interference=products.loop.total.finite.real();
```

The signed complex amplitude uses the scattering plane convention
and the same order of helicities as the photonic term. Select `neutral`
or `charged` in place of `loop` to isolate each contribution. For
`spin` and `products`, replace `total` with `four` to recover the
four-denominator part, `upper` for cancellation on the incident line,
`lower` for cancellation on the outgoing line or `both` for cancellation
on both lines. The interference includes the color sum, the initial
spin average and the full photon, $Z$ and Higgs tree. The products retain
the complex coefficients after the spin sum. The interference is the real
part, as in the example above.

The sewing uses no gauge parameter. The products joining these two lines
enter the combined weak correction together with the vertices,
two-point products and counterterms. Neither command changes the
inclusive rate.

## Inspect a weak vertex on either fermion line

The same linked project can place a weak correction at the incident
or outgoing vertex. In this contribution the loop contains two fermions
and one massive boson. For example, a charged correction on the top line
has a bottom on either side of the neutral insertion and a $W$ joining
them. The other line keeps its tree coupling.

```sh
"$p/photonic/pair-run" --weak-vertices models 500 0.3
```

The program prints the UV coefficient and the finite part of the
interference with the tree amplitude. The incident and outgoing rows
specify which vertex carries the loop. The neutral and charged totals
group the same terms by the exchanged boson inside the loop. Each
grouping adds up to `Incident + outgoing` before the angular shift. Select `incident` or `outgoing` in
C++ for the first grouping, `neutral` or `charged` for the second and
`loop` for their common sum.

For a signed amplitude use the same process and event as above.

```cpp
const auto vertices=process.weak_vertices();
const auto state=vertices.helicity({-1,1,-1,1});
const auto incident=state.incident.total.finite;
const auto outgoing=state.outgoing.total.finite;
const auto uv=state.loop.total.uv;
const auto finite=state.loop.total.finite;
const auto interference=vertices.loop.total.finite.real();
const auto shift=state.loop.rational.finite;
const auto continued=vertices.loop.continued.finite.real();
```

Select `projected` for the term retaining all three denominators.
The left and right internal fermions are ordered along the spinor product
at the corrected vertex. A factor $r^2-m^2$ from a spinor contraction
cancels the denominator of that fermion. The terms `first` and `second`
have the left or right denominator canceled, respectively. For `both`,
only the massive boson denominator remains. The member `total` includes
all four terms with the four-dimensional numerator. The last two rows
show the [finite change from continuing the angular contractions](SM-pair-weak-vertex.md)
and the sum including this change, called `rational` and `continued` in C++.
External spinors remain two-component throughout. The combined weak
correction uses the continued numerator. The program keeps these
bare coefficients separate from the inclusive rate.

To inspect the formula with the same helicities and masses before
numerical evaluation, use the symbolic HEPCAT interface.

```cpp
#include "sm_pair_weak_vertex.hpp"
#include "model.hpp"

hepcat::model sm("models",1,"SM",4);
const auto exact=hepcat::sm_loop::sew_pair_weak_vertices(sm,"e","t",{-1,1,-1,1});
const auto latex=exact.outgoing.total.latex();
const auto mathematica=exact.loop.continued.mathematica();
```

## Inspect a vertex with two internal bosons

In a [second set of vertex corrections](SM-pair-boson-vertex.md) the neutral exchange attaches to
two massive bosons. A single fermion joins their other ends. In top
production, for example, a bottom quark joins a pair of $W$ bosons on
the outgoing line. The photon, $Z$ and Higgs can each couple to this
pair. For neutral bosons the internal fermion has the external flavor.

```sh
"$p/photonic/pair-run" --boson-vertices models 500 0.3
```

The incident and outgoing rows show the vertex corrected on each line.
`Dual projection` keeps the dual dyad sum at each vector exchange and
includes scalar exchange. `Total` restores the longitudinal products.
The program prints the UV coefficient and the finite part of the
interference. The final row includes the finite change from continuing
the angular contractions. These quantities are still unsubtracted.

With the same linked process and kinematics, read the signed complex
amplitude or its interference with the tree.

```cpp
const auto bosons=process.boson_vertices();
const auto helicity=bosons.helicity({-1,1,-1,1});
const auto projected=helicity.loop.projected.finite;
const auto amplitude=helicity.loop.continued.finite;
const auto pole=helicity.loop.continued.uv;
const auto real_interference=bosons.loop.continued.finite.real();
```

Use `incident` and `outgoing` to separate the two lines, or `neutral`
and `charged` to group the same contributions by internal boson species.
Each grouping sums to `loop`. The four-dimensional result is `total`.
Adding the finite `rational` term gives `continued`. This is the
contribution entering `weak_result()`. It stays outside `inclusive()`.

To extract the matching symbolic expression, use the same model.

```cpp
#include "sm_pair_boson_vertex.hpp"
#include "model.hpp"

hepcat::model sm("models",1,"SM",4);
const auto formula=hepcat::sm_loop::sew_pair_boson_vertices(sm,"e","t",{-1,1,-1,1});
const auto charged_tex=formula.charged.continued.latex();
const auto total_wl=formula.loop.continued.mathematica();
```

## Separate massless-beam benchmark

The explicit `--spinas-massless` export uses the inputs of the
[MadLoop benchmark](../../tests/checks/ew-charged-pair-madloop/README.md).
Here $m_t=173$ GeV, the other fermion masses vanish and $M_W=80.419$ GeV.
Use a separate directory for this benchmark. Its optional one-loop program
links the HEPCAT libraries and the same [COLLIER](SM-pair-integrals.md)
build as HEPCAT. Set `COLLIER_ROOT` to that installation or build directory.

```sh
v=tests/results/ew-pair-benchmark
q=tests/results/spinas-output/charged-pair-benchmark
cmake -S csource -B "$v" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
    -DHEPCAT_SM_PAIR=ON -DCOLLIER_ROOT="$COLLIER_ROOT" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$v" --target hepcat-sm-loop -j2
"$v/hepcat-sm-loop" models pairs --spinas-massless "$q"
cmake -S "$q" -B "$q/build" -DHEPCAT_BUILD="$PWD/$v" \
    -DSPINAS_ROOT="$SPINAS_ROOT" -DCMAKE_BUILD_TYPE=Release
cmake --build "$q/build" -j2
"$q/build/pair-run" models 500 0.3 32
ctest --test-dir "$v" -R '^sm_pair_spinas$' --output-on-failure
```

Here the final argument is the quadrature order. The extra header
`pair_nlo.hpp` supplies `pair_project::nlo`. Its `virtual_result()`
calls `evaluate_massive_pair` and returns the unaveraged coefficients
and fixed-helicity complex amplitudes. The finite spin-averaged virtual
interference is `virtual_amp2()`. For `integrate(s,order,muF)` the
generated SPINAS kernel supplies the interference of initial and final
emission. HEPCAT supplies the other radiation integrals, beam subtraction,
virtual terms and quadrature. The rate is the $\overline{\rm MS}$ hard
coefficient before convolution with lepton distributions. The default
factorization scale is $\sqrt{s}$.

The test builds the stand-alone and linked massive projects and the
linked massless benchmark. It compares the Born and coherent real squares
with independent MadGraph samples. At physical masses, the signed virtual
coefficients and integrated rate are checked against a separate HEPCAT
evaluation that reads the model directly. This includes the signed
closed-fermion amplitudes for all 16 helicities, the combined rate and
a check that changing a spectator mass causes the program to reject
the model. The generated momentum interface
also compares 21 Born and virtual interferences to the [massive MadLoop
reference](../../tests/checks/ew-photonic-madloop/README.md). It also
checks the closed-fermion interference directly at the 21 electron points
in the [MadLoop and on-shell comparison](../../tests/checks/ew-fermion-pair-madloop/README.md).
See [closed fermions](SM-pair-closed.md) for the symbolic amplitudes.

For the weak four-link terms the test generates both top and bottom
projects. For each final pair it checks all 16 helicities against the
direct HEPCAT evaluation at three energies. It then passes momenta to the
SPINAS projects and compares each interference with [MadLoop](../../tests/checks/ew-weak-box-madloop/README.md)
at seven angles for each of 400, 500 and 750 GeV. The generated projects
also check the ultraviolet poles and complex finite parts of the three
terms with canceled denominators against the [independent helicity
amplitudes](../../tests/checks/ew-weak-lower-reference/reference.csv).
These checks use the model electron mass, both final flavors, neutral
and charged exchange, three kinematic points and all 16 helicities.

For vertices with two internal fermions, the test compares each generated project's
three-denominator projection against [MadLoop](../../tests/checks/ew-weak-vertex-madloop/README.md)
at the same 21 points in each sector. It checks the single pole and both
parts of the finite product $2\overline{B^*V}$, where $B$ is the tree
amplitude and $V$ the vertex contribution. Only the real part gives the
interference in the cross section. For all 16 helicities it also checks
that the two ways of grouping the terms agree and that the weighted spin
sum gives the reported interference.

For vertices with two internal bosons, a [separate MadLoop sample](../../tests/checks/ew-boson-vertex-madloop/README.md)
tests the dual projection at the same 21 points. The generated code
also compares the signed amplitudes including the angular shift with
a direct HEPCAT evaluation at three energies and all 16 helicities.

For the combined weak correction the test checks all 16 signed helicities
at three points for both final flavors against a direct evaluation.
It checks the UV cancellation, compares the constituent amplitudes
with the individual calls above and reconstructs the complex spin sum
from the weighted helicity amplitudes.

For the sum of weak and photonic terms, the test reconstructs the
interference from all 16 complex spin amplitudes and compares the
top result with the sum of the independent photonic and weak MadLoop
tables at 21 points. It checks the integrated top and bottom rates at
500 GeV, verifies the cancellation of the soft poles and tests that an
unrestricted bottom integral fails at the zero-width poles.

In the massless benchmark, the virtual interferences are checked against MadLoop
and the integrated interference is compared with the native evaluation
at the same integration order.
