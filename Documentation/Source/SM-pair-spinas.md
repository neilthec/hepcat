# SPINAS output for charged-pair production

The default example is $e^-e^+\to t\bar t$ with and without a resolved
photon. It keeps both fermion masses and uses the electroweak inputs of
model 1. The exchanged particles have zero widths, and the outgoing
fermions are stable. This export gives the Born and real matrix elements.
An inclusive NLO prediction for massive beams also needs the massive
virtual correction and the unresolved contribution.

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

The test builds both projects, compares their Born and coherent real
squares with the independent MadGraph samples and checks the massless-beam
virtual interferences against MadLoop. It also compares the integrated
interference to the native HEPCAT evaluation using the same quadrature.
