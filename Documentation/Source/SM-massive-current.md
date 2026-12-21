# Massive electroweak currents at one loop

Calculate a neutral vector or Higgs decay into a charged fermion pair, a
charged vector decay into a doublet, or the crossed decay of the heavier
fermion. The charged fermions have positive pole masses. A neutrino has
zero mass. Use [the massless calculation](SM-ew-current.md) if both
daughters are massless. The weak mixing angle is set by the pole masses,
the flavor mixing matrix is the identity and the widths vanish. These
results include virtual weak and photonic corrections and inclusive
single-photon radiation. QCD is separate.

```sh
b=tests/results/massive
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" -j2 --target hepcat-sm-loop hepcat-loop-formulas \
    test_sm_massive_current test_sm_massive_photon test_sm_charged_photon test_sm_triangle
"$b/hepcat-sm-loop" models massive
ctest --test-dir "$b" -R '^sm_(massive|charged_photon|triangle)' --output-on-failure
```

The example fixes the nonzero quark masses to 173 and 4.7 GeV and
uses a common charge prescription with the independent reference.
Each entry in the first four columns after the decay is in GeV squared.
The virtual columns are the coefficients of \(2\operatorname{Re}(B^*V)\)
with initial averages and final sums. The pole multiplies the stripped
single infrared pole. The corresponding real pole has the opposite sign.

| Decay | Born | Virtual pole | Virtual finite | Real finite | Inclusive width (GeV) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Z to b B | 1696.15894 | 2.22988862 | -73.8837894 | -10.9999766 | 0.349657107 |
| h to b B | 33.9674378 | 0.05039697 | -1.17120942 | -0.22298763 | 0.005169513 |
| t to b W+ | 16569.0373 | 25.5400337 | -122.281899 | -101.321417 | 1.47134415 |

## Work with the spinor coefficients

```cpp
#include "model.hpp"
#include "sm_massive_current.hpp"
#include <iostream>

void example(const std::string& models) {
    using namespace hepcat::sm_loop;
    hepcat::model sm(models,1,"SM",4);
    auto z = sew_massive_current(sm,"b","Z");
    auto h = sew_massive_current(sm,"b","h");
    auto t = sew_massive_current(sm,"b","t","W+");
    auto w = sew_massive_current(sm,"nl","l","W-");
    std::cout << t.left.tree.latex() << '\n';
    std::cout << t.left.counterterm.mathematica() << '\n';

    ew_inputs in;
    in.masses.fill(0);
    in.masses[0]=173;
    in.masses[1]=4.7L;
    in.mw=80.419L;
    massive_current_options scheme;
    scheme.charge_at_mz={"b"};
    auto x=evaluate_massive_current(t,sm,in,scheme);
    std::cout << x.left.primary.uv << ' ' << x.single_pole+x.real.single_pole << '\n';
    for (const auto& row:x.helicities) {
        const auto& a=row.amplitude;
        auto finite=2*row.weight*std::real(std::conj(a.tree)*a.finite);
        std::cout << row.first << ' ' << row.second << ' ' << finite << '\n';
    }
    std::cout << evaluate_massive_current(w,sm).inclusive_width << '\n';
}
```

Use particle names for both fermions. The model row in all-incoming
order has the first particle, the antiparticle of the second and the
boson. For the vector decay use `"t","b","W-"` for \(W^+\to t\bar b\)
if the chosen masses open this channel. For \(t\to b W^+\) use
`"b","t","W+"`. The second particle becomes the parent if its mass
exceeds the sum of the other two. A boson decay requires the boson
to exceed the two-fermion threshold.

The calculation enumerates proper cycles of the elementary model.
With \(p\) entering, \(q\) leaving and \(a\) the massive polarization
dyad, the primary coefficients multiply \(\langle q|a|p]\) and
\([q|a|p\rangle\). The second pair multiplies
\((p,a)[qp]\) and \((p,a)\langle qp\rangle\) in the same chiral
order. A scalar has just the two like ends. The product of a dyad
with its adjugate gives its determinant.

For the two shifted links \(k-p\) and \(k-q\), give their simplex
parameters the names \(x\) and \(y\). The term linear in the loop
momentum integrates to the moment of \(xp+yq\). For the product
\(k(k,a)\) keep the moment of \((xp+yq)(xp+yq,a)\) and the term
proportional to \(a\). To obtain the latter, take the trace using
\(k^2=(k^2-u)+u\), where \(u\) is the squared mass of the first
link. The first term cancels that link and leaves a bubble. Dividing
the residual trace by \(D\) determines the coefficient of \(a\).
Leave \(D=4-2\epsilon\) until after multiplication by the poles of
the integrals.

This procedure avoids inverse powers of \(p^2q^2-(p,q)^2\).
A charged exchange can have a nonconserved second end. In that case
the extra coefficient of \((p-q,a)\) is available in
`massive_end::displacement`. Keeping this term permits direct contraction
with the other spinors without dividing by \((p-q)^2\).

The reduced coefficients contain `LoopS`, the squared mass of the
**boson** in either crossing, tadpoles, bubble moments and
[triangle moments](SM-triangle.md). An on-shell photon corner with
two adjacent massive lines requires its separate soft integral.
Neutral vertices and their counterterms exclude the diagonal photon.
The `photon` member supplies that [whole contribution](SM-massive-photon.md).
For a charged current the photon is already included in the vertex
and counterterm. The [real photon](SM-charged-photon.md) also couples
to the charged vector. The numerical result combines all terms once.

The default [charge subtraction](SM-ew.md) uses zero momentum for each
massive charged field and the Z pole for each massless charged field.
`charge_at_mz` moves additional massive fields to the Z pole. The
example shifts only the bottom and leaves the top at zero momentum.
`cutoff_fraction` changes the integration partition between 0 (excluded)
and 1 (included). It is not an experimental photon cut.

Each row in `helicities` has the first daughter along the positive
third axis in the parent rest frame. Use twice the outgoing helicity
for a fermion and the physical helicity for the W. Each allowed pair
selects one parent spin. Apply `weight` when squaring or interfering
the result. The phase convention within a row is the same for the
tree and loop. The tree interference does not measure an independent
absorptive phase.

## Print symbolic results

```sh
f="$b/hepcat-loop-formulas"
"$f" models sm massive.Z.b.b.L.ct latex
"$f" models sm massive.Z.b.b.photon.finite mathematica
"$f" models sm massive.h.b.b.R.vertex mathematica > "$b/h.wl"
"$f" models sm massive.W+.b.t.R.momentum mathematica > "$b/top.wl"
"$f" models sm massive.W+.b.t.crossed.square latex
"$f" models sm massive.W-.nl.l.decay.soft plain
```

Choose `L` or `R` with `tree`, `vertex`, `momentum` or `ct`.
For a diagonal photon choose `photon.single` or `photon.finite` for
the virtual interference. Use `decay` or `crossed` with `born`,
`square`, `single`, `soft` or `remainder` for the Born square, the
radiative square and the three integration densities.

## Independent checks

[MadLoop and MadGraph inputs](../../tests/checks/massive-ew-madloop/README.md)
include 24 virtual results, 108 daughter helicity pairs and 60 radiative
points. The W decay into a top uses artificially light top masses and
the tau test is for real radiation only. These are separate comparisons
of matrix elements. The inclusive widths above use HEPCAT integration.
The [regression](../../tests/checks/sm-massive-current.cpp) also sums
the helicities against a direct spin projection, compares the finite
change of charge prescription, and tests the UV and IR cancellations,
charge conjugation, scale, integration partition and the small-mass
limit against the massless inclusive widths. No four-leg weak
exchange or event generator is part of this calculation.
