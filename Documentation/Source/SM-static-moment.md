# Massive electromagnetic vertex at the photon pole

The real photon point for equal external masses does not admit a real decay
with nonzero photon energy. The static form factors are defined by the
analytic projection at $k^2=0$, with $k=p'-p$ and $p^2=p'^2=m^2$. Keep
the two spinors independent. In particular, taking $k=0$ as a matrix
would throw away the entire magnetic amplitude.

```cpp
#include "model.hpp"
#include "sm_static_spinas.hpp"
hepcat::model sm("models",1,"SM",4);
const auto f=hepcat::sm_loop::sew_static_moment(sm,"m");
const auto x=hepcat::sm_loop::static_spinors(sm,f);
const auto tex=x.loop.latex_compact();
const auto wl=x.loop.mathematica_compact();
const auto v=hepcat::sm_loop::evaluate_static_moment(f,sm);
```

Here `m` means the muon. The same interface takes every massive charged
fermion in model 1. All charged masses and Yukawa couplings are retained.
The lower-level `static_moment_integral` and the exported symbol
`LoopStatic[i,j,s,a,b]` evaluate or represent

$$J_{i,j}(s,a,b)=\int_0^1
\frac{t^i(1-t)^j\,dt}{(1-t)a+t b-t(1-t)s-i0}.$$

The indices are nonnegative with $i+j\le3$. The denominator uses squared
masses, $s=m^2$. We cancel removable endpoint factors exactly, subdivide
the regular integral near hierarchically light masses and use the causal
logarithm for open cuts. Coincident interior roots require a separate
threshold analysis and raise an exception.

## Spin amplitudes

`LoopWave[1,i,j]` describes the incoming spinor columns $L,R$ and
`LoopWave[2,i,j]` the crossed outgoing rows $L',R'$. Index $i=1,2$
selects the chirality and $j=1,2$ selects its component. The matrices
`LoopP[3,i,j]` and `LoopPolarization[3,i,j]` are $k$ and $a$.
An overbar here denotes the two-by-two adjugate. No complex conjugation
is implied. With $pR=mL$, $L'p'=mR'$ and the corresponding adjugate
equations, the tree and the renormalized loop are

$$
B=eQ(L'aR+R'\bar a L),\qquad
V=\frac{eQF_2(0)}{2m}(L'k\bar a L+R'\bar k a R).
$$

This is equivalent to $F_2(0)[B-eQ(p,a)(L'L+R'R)/m]$. Replacing $a$
by $k$ makes the loop vanish because $k\bar k=0$. The charge subtraction
uses the derivative of the two-point product and the neutral mixing
and electric charge shifts. The real on-shell prescription gives
$F_1(0)=1$, so the one-loop charge term is zero. Both field shifts
and the proper vertex are available separately. The magnetic term
retains the absorptive part of the charged cut. The top is an unstable
real-pole projection, and quark moments refer to perturbative partons.

## Generate, compile and test

```sh
b="$PWD/tests/results/loop-build"
out="$PWD/tests/results/static-example"
cmake -S csource -B "$b" -DBUILD_TESTING=ON -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$b" --target hepcat-sm-loop hepcat-loop-formulas test_sm_static_moment -j2
"$b/hepcat-loop-formulas" models sm static.t.loop latex
"$b/hepcat-loop-formulas" models sm static.e.F2 mathematica
"$b/hepcat-sm-loop" models static-moments --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$b" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" -j2
"$out/build/moment-run" models
ctest --test-dir "$b" -R '^sm_static_moment' --output-on-failure
```

Set `SPINAS_ROOT` to SPINAS before configuring. Each generated
`static_project::current(sm,field)` computes the integrals once.
Its `amp(in,out,k,a)` uses two SPINAS `cvector` objects per end
and two `cmatrix` arguments. The spin labels need not be tied to real
external particles. The user supplies on-shell spinors and a null
transverse photon. The tests use a nonzero nilpotent momentum and
both chiralities. They compare the actual symbolic products and the
exported complex amplitudes with the independent Gordon contraction.

The [independent Feynman check](../../tests/checks/static-magnetic-reference)
integrates the full magnetic coefficients, including photon attachments
to both the charged vector and the partner. The electromagnetic coefficient
includes QCD for quarks. There is no physical on-shell MadLoop three-leg
rate at this invariant.
The [separate MadLoop check](../../tests/checks/static-madloop/README.md)
uses elastic scattering to isolate the target vertex. It extracts the
difference of magnetic and electric spin projections at seven nonzero
spacelike transfers, then extrapolates the difference to zero. It
retains the original CutTools diagnostics alongside a binary128 COLLIER
reduction of the MadLoop numerator for the light masses. This is a check
of the magnetic coefficient, including its absorptive part. It does
not test the full elastic scattering amplitude.
