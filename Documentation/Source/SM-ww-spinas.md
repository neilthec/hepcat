# W pair production with SPINAS

The process is $\ell^-\ell^+\to W^-W^+$, with both final particles on
shell. We keep the mass of the incident charged lepton. The example uses
the elementary interactions of model 1, diagonal quark mixing, real pole
masses and zero widths.

The generated project computes the Born amplitude from SPINAS spinors. It
links to HEPCAT for the virtual contributions. The default
returns [closed fermion loops](SM-ww-closed.md) with their counterterms.
Use `--current` for the [open charged current](SM-ww-current.md),
`--neutral` for the [incoming neutral vertex and shifts](SM-ww-neutral.md)
and `--outgoing` for the [proper bosonic vertices](SM-ww-outgoing.md).
Use `--full` to include all these terms together with the boxes and
local four-point contributions. The ultraviolet pole cancels. The
electroweak cross section also requires subtraction and integration of
[real photon emission](../../tests/checks/ew-ww-real/). Fixed-angle results are matrix elements before flux and
phase space. The optional angular integral includes both factors and
is available only for the finite closed-fermion contribution.

## Build and run

First build the `hepcat-sm-loop` target with `HEPCAT_SM_PAIR=ON` and
COLLIER as in the [integral example](SM-pair-integrals.md). From the
repository root, adjust the two library paths below.

```sh
b="$PWD/tests/results/build"
spinas="$PWD/../spinas"
out="$PWD/tests/results/ww-spinas"
"$b/hepcat-sm-loop" models ww --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$b" \
      -DSPINAS_ROOT="$spinas" -DCMAKE_BUILD_TYPE=Release
cmake --build "$out/build"
"$out/build/ww-run" models 500 0.3
```

The executable takes the **energy** in GeV followed by the cosine of the
angle from the incident negative lepton to the outgoing $W^-$. The
example prints the spin averages and one signed amplitude with both
W bosons longitudinal. At the point above, the electron beam gives
a Born spin average of $0.06618308602335$. The Born amplitude for
$(-,+,0,0)$ is $-0.13235911983456$.

To choose the incoming lepton in C++, use `"e"`, `"m"` or `"l"` for
electron, muon or tau. Use a separate directory for each export.

```cpp
#include "model.hpp"
#include "sm_ww_spinas.hpp"

hepcat::model sm("models",1,"SM",4);
hepcat::sm_loop::write_ww_spinas(sm,"e","tests/results/ww-spinas",
                                 hepcat::sm_loop::model_ew_inputs(sm));
```

The generated header stores the masses, scale, charge and products
of three-point couplings used in the calculation. The project checks
the model before evaluating an event. Regenerate after changing the
inputs, including masses that occur only inside a loop.

## Signed amplitudes

Link your program to the generated `ww-core` target. Here the first
argument of `set_kinematics` is $s$, the **squared** energy in
GeV$^2$. The second argument must be strictly between $-1$ and $1$.

```cpp
#include "ww.hpp"

hepcat::model sm("models",1,"SM",4);
ww_project::pair process(sm);
process.set_kinematics(500.L*500.L,0.3L);
const ww_project::spin h{-1,1,0,0};
const auto born=process.amp(h);
const auto loop=process.virtual_amp(h);
const auto tree_square=process.amp2();
const auto interference=process.virtual_amp2();
const auto complex_projection=process.interference();
```

The entries of `h` are twice the physical helicities of
$\ell^-,\ell^+,W^-,W^+$ in that order. Use $\pm1$ for leptons and
$-2,0,+2$ for each W. The finite coefficient `loop.finite` retains
both the real and the imaginary part. Inspect `loop.uv` and `loop.ir`
for residual poles. The loop is evaluated once for all spins at a
given event. Setting a new point invalidates the previous result.

To supply four future-directed momenta instead, call
`process.set_momenta(p1,p2,p3,p4)` in the same particle order. Each
array contains the energy followed by the three spatial components.
The program uses the incoming invariant and scattering cosine to
reconstruct the center-of-mass point with $W^-$ in the $xz$ plane at
azimuth zero. The returned spins and phases refer to this frame even
when the supplied event is boosted.

## Open charged current

Use the same generated project. For the open charged current, run

```sh
"$out/build/ww-run" --current models 500 0.3
```

With the same event and twice-helicities as above, use these calls in C++.

```cpp
const auto amplitude=process.current_amp(h);
const auto spin_average=process.current_interference();
```

The first call evaluates both ends and the neutrino insertion together
with the shifts assigned to this exchange. The second forms twice the
product with the conjugate of each SPINAS tree before summing. Both
return the UV pole, IR pole and finite part in `.uv`, `.ir` and
`.finite`. The spin-averaged real coefficients at this point are
$-0.006691301752$, $0.01699266551$ and $0.1877914050$ respectively.
The missing virtual contributions and real radiation are needed before
integrating the correction. To access each piece, call
`process.current_result().helicity(h)`.

## Incoming neutral vertex

Run the linked example with the same inputs.

```sh
"$out/build/ww-run" --neutral models 500 0.3
```

For a fixed spin and for the spin average, respectively, use

```cpp
const auto neutral=process.neutral_amp(h);
const auto average=process.neutral_interference();
```

The neutral correction includes the incident lepton end, the bosonic
two-point insertions and the shifts assigned to photon, Z and Higgs
exchange. At this point the spin-averaged interference has UV coefficient
$-0.00849127342$, IR coefficient $-0.0117752016+0.00144328573i$ and
finite part $-0.141488483-0.0175473141i$. Use
`process.neutral_result().helicity(h)` for individual terms. Setting
a new event invalidates all saved spin amplitudes. The
[neutral test](../../tests/checks/sm-ww-neutral.cpp) checks the generated
client at all 324 electron-beam spins and compares the complex
interference projections with MadLoop.

Use `ww-run --outgoing models 500 0.3` to evaluate the [bosonic W pair
vertices](SM-ww-outgoing.md). The corresponding calls are
`process.outgoing_amp(h)`, `process.outgoing_interference()` and
`process.outgoing_result()`. They share the event set by
`set_kinematics` or `set_momenta`.

### Renormalized virtual amplitude

Run `ww-run --full models 500 0.3`. Call `process.full_amp(h)` for the
signed amplitude, `process.full_result()` for the event and
`process.full_interference()` for the spin-averaged complex interference.
The [virtual example](SM-ww-virtual.md) explains how to read the soft
pole and the finite part. The original `virtual_amp(h)` and
`virtual_amp2()` calls still refer to the closed fermion sector.

## Where SPINAS enters

The program uses the two spinors of each external W. For $\lambda=\pm1$
the spinor product is $\lambda\sqrt{2}\,|p^\lambda\rangle[p^\lambda|/M_W$.
For helicity zero it is

$$
 \frac{|p^-\rangle[p^+|+|p^+\rangle[p^-|}{M_W}.
$$

The neutral three-vector product, the charged link between the two
lepton ends and the scalar product are contracted with these matrices.
The interference uses the SPINAS Born amplitude for the **same** spin
choice as the loop correction,

$$
 \texttt{virtual\_amp2()}=
 \frac14\sum_{h} 2\operatorname{Re}
 \left[\mathcal M_0(h)^*\mathcal M_{1,\mathrm{closed}}(h)\right].
$$

There is no square of the one-loop amplitude in this result.
`interference()` returns the complex product before taking its real
part. At 500 GeV and cosine 0.3, `virtual_amp2()` is
$0.00670930864720$.

## Integrated rates

The exported program can also call the linked HEPCAT angular integral.

```sh
"$out/build/ww-run" --rate models 500 32
```

Here 500 is the energy in GeV and 32 is the Gauss order (8 through 256).
No angular cut is imposed. For the electron beam the Born cross section
is 7.54971110 pb. The closed fermion correction adds 0.70777210 pb.
This partial correction alone does not give the full NLO result.

In C++ use the squared energy and convert from GeV$^{-2}$ to pb.

```cpp
const auto rate=process.integrate(500.L*500.L,32);
const auto born_pb=389379338.L*rate.born;
const auto correction_pb=389379338.L*rate.interference;
```

This call leaves the saved event unchanged. The linked integral
resolves the small momentum transfer at forward angles by a logarithmic
change of variables. The regression integrates the generated SPINAS
weights separately with $\cos\theta=1-2u^4$, $0<u<1$.

## Check the project

With `SPINAS_ROOT` configured in the HEPCAT build, run
`ctest --test-dir "$b" -R '^sm_ww_spinas$' --output-on-failure`.
The [regression](../../tests/checks/sm-ww-spinas.cpp) checks all 36
helicities at each of nine electron-beam points against the
[separate Feynman calculation](../../tests/checks/ew-ww-reference/)
and compares the polarized and spin-averaged Born squares and both
interference projections with
[MadLoop](../../tests/checks/ew-ww-madloop/). It also checks boosted
momentum input and rejects a changed spectator mass. Neither reference
is used to calculate the amplitude.
