# Photon exchange and emission from a massive fermion pair

For an on-shell scalar Higgs or neutral vector, use the elementary model
and name the fermion at the first end. Both daughters have the same
positive pole mass. The result contains the Born term and the photon
correction. Add the other weak corrections to the interference only once.
They should omit the photon contribution to the two field shifts and,
for a Higgs, the photon shift of the Yukawa mass.

```cpp
#include "model.hpp"
#include "sm_massive_photon.hpp"
#include <iostream>

using namespace hepcat::sm_loop;
void example(const std::string& models) {
    hepcat::model sm(models,1,"SM",4);
    auto b = sew_massive_photon(sm,"b","Z");
    std::cout << b.vertex.momentum.finite.latex() << '\n';
    std::cout << b.square.mathematica() << '\n';
    std::cout << b.real.remainder_density.latex() << '\n';
    ew_inputs in;
    auto z = evaluate_massive_photon(b,sm,in);
    std::cout << z.born << ' ' << z.finite << ' ' << z.real.finite
              << ' ' << z.inclusive_width << '\n';
    std::cout << radiative_square(b,sm,in,500,700) << '\n';
}
```

The [open line](SM-open-line.md) gives the complex form factors before
projection, in units of \(e^2Q_f^2/(16\pi^2)\). The amplitude with the
extra momentum insertion matters even for a transverse current. In the
interference its weight is \(-2N_c m(s-4m^2)g_V^2/3\).
The two Born weights are \(4N_c(s+2m^2)g_V^2/3\) and
\(4N_c(s-4m^2)g_A^2/3\). A scalar has just
\(2N_c(s-4m^2)y_f^2\). The member `vertex` retains all the unprojected
coefficients and their common factor. The projected virtual interference
and integrated real correction have the units of the Born square and
include all couplings, final colors and any parent spin average. The
mass removes the collinear pole. The single soft pole in the interference
is canceled by `real.single_pole`. The widths include
\(\beta/(16\pi\sqrt{s})\), with \(\beta=\sqrt{1-4m^2/s}\).

For the local real square set `LoopS` to the parent mass squared and
`s13`, `s23` to twice the momentum products with the photon. The two
invariants exclude the fermion mass. The symbolic real densities use
`mu2` for the scale squared. Integrate `single_density` and `soft_density`
with respect to \(z\) from \(-1\) to \(1\). In the pair frame \(z\)
is the cosine of the angle between the first fermion and the photon.
Also integrate `remainder_density` over \(0<x<\beta^2\), where
\(x=2 E_\gamma/\sqrt{s}\) in the parent frame. This representation
subtracts the soft limit over the entire range. The numerical
implementation integrates the angle analytically in the finite remainder.
Changing the optional cutoff fraction only transfers terms between the
two integrals. The width includes all photon energies and directions.

The regression `test_sm_massive_photon` tests the light lepton limit,
charge and color normalization, scale and subtraction independence,
and an independent quadrature of the exported densities. Independent
MadGraph checks cover 12 points for each of \(Z\to b\bar b\gamma\)
and \(h\to b\bar b\gamma\). Pass the model directory and
`tests/checks/massive-ew-madloop/real.csv` to the executable. Use
[the light-current calculation](SM-ew-current.md) when the external
masses are exactly zero.
