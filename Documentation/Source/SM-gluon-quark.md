# One or two incoming gluons and an open quark pair

The same two-component [open spin sums](SM-boson-pair.md) work when a
massless gluon is present. Keep the color coefficients until the
amplitude is squared. For each process HEPCAT supplies the tree
amplitude and separate electroweak and QCD one-loop corrections.
All masses and couplings come from model 1.

| Incident pair | Outgoing particle 3 | Outgoing particle 4 | Families |
| --- | --- | --- | ---: |
| GA, GZ, Gh | u, d, c, s, t, b | corresponding antiquark | 18 |
| W+G | u, c, t | D, S, B respectively | 3 |
| W-G | U, C, T | d, s, b respectively | 3 |
| GG | u, d, c, s, t, b | corresponding antiquark | 6 |

## Construction

The elementary three-point amplitudes determine the coupling and the
allowed sequences of fields. HEPCAT follows one orientation of the
open quark line. The other part of a cut carrying a gluon transports a
spinor dyad \(u\). If a gluon with momentum \(p\) and polarization
\(e\) joins it, the new dyad is
\[
  (2\ell+p)\cdot e\,u+2[p(e\cdot u)-e(p\cdot u)].
\]
Here \(x\cdot y=\tfrac12{\rm tr}(x\bar y)\). The local part for
two adjacent insertions \(x,y\) is
\[
  -(x\cdot y)u+2[x(y\cdot u)-y(x\cdot u)] .
\]
Both orders are included. These rotations act on the two spin indices.
The spin sums at internal ends have already been performed before
tensor integration.

One gluon gives \(T^a_{ij}\) times one coefficient. Two give
\[
 {\cal M}_{ij}^{ab}=(T^aT^b)_{ij}{\cal M}_1
                  +(T^bT^a)_{ij}{\cal M}_2
                  +\delta^{ab}\delta_{ij}{\cal M}_3 .
\]
The quark has index \(i\) even when it appears last. A gluon inserted
on an adjoint segment acts by a commutator. For example, inserting \(A=T^a\)
on the quark line and \(B=T^b\) on its adjoint partner gives
\[
 \sum_c T^c A [T^c,B] = -\tfrac14\delta^{ab}{\bf 1}.
\]
This follows directly from
\(\sum_c T^c X T^c = \tfrac12 {\rm tr}(X){\bf 1}-X/(2N_c)\).
Two ordered insertions on the adjoint line give
\(\tfrac14\delta^{ab}{\bf 1}+N_c AB/2\). The open-line terms
join the transverse gluon exchange, the closed three-point amplitudes
and their allowed local and residue shifts. In particular the singlet
correction can interfere with both tree orders even though
\({\cal M}^{\rm tree}_3=0\).

Use six active quark flavors in the \(\overline{\rm MS}\) coupling
shift and real on-shell masses and external residues. The massless
two-point moment retains \(1/\epsilon_{\rm UV}-1/\epsilon_{\rm IR}\).
For the QCD correction the coefficient of \(1/\epsilon_{\rm IR}^2\)
is \(-n_g C_A g_s^2 B/(16\pi^2)\) where \(n_g\) counts incident gluons
and \(B\) is the corresponding Born coefficient. A term proportional
to \((D-4)^2\) can therefore contribute at finite order.

## Formulas and events

```cpp
using namespace hepcat::sm_loop;
const hepcat::model sm("models",1,"SM",4);
const auto f=sew_gluon_quark(sm,"GG","t",'x','y',-1,1);
const auto second=f.at(1).qcd.latex_compact();
gluon_quark process(sm,"GG","t",model_ew_inputs(sm));
const auto point=process.evaluate(500.L*500.L,-.4L);
const auto colors=point.helicity(-2,2,-1,1);
const auto fixed=interfere(colors);
const auto average=point.sum();
```

Include `model.hpp` and `sm_gluon_quark.hpp`. Keep the model alive
as long as the process. Species, spin conventions and event coordinates
follow the [electroweak client](SM-boson-pair.md) with `x`, `y` for a
gluon. Numerical evaluation requires `HEPCAT_SM_PAIR`. Fixed-spin
amplitudes have members `tree`, `ew`, `qcd` with `uv`, `ir2`, `ir`
and `finite` in each virtual term. `interfere` sums all colors at
fixed spin. `sum` additionally sums outgoing spins and divides by
the incident spin and color counts. Both return the tree square and
complex \(2B^\dagger {\cal C} V\). With one gluon \({\cal C}=4\).
With two gluons it is
\[
 {\cal C}=\begin{pmatrix}
 16/3&-2/3&4\\ -2/3&16/3&4\\4&4&24
 \end{pmatrix}.
\]
The gluon spin and color average is \(1/16\) per incident gluon.

```sh
build/hepcat-loop-formulas models sm gluonquark.GG2.t.xy.-+.qcd mathematica
build/hepcat-sm-loop models gluon-quark GG t --spinas tests/results/GG-top
cmake -S tests/results/GG-top -B tests/results/GG-top/build -DHEPCAT_BUILD="$PWD/build" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build tests/results/GG-top/build
tests/results/GG-top/build/pair-run models 500 -0.4
```

The formula selector numbers the basis starting at 1. The SPINAS
project contains one set of expressions per basis tensor. Its
`gluon_quark_project::process` exposes `amp`, `amp2` and
`interference`, with the same momentum and scale setters as the
electroweak client. It reports virtual corrections. A hadronic cross
section also needs real radiation, subtraction and initial-state
factorization.

## Regression checks

```sh
ctest --test-dir build --output-on-failure -R '^(sm_gluon_quark.*|sm_tensor_laurent)$'
```

The [signed references](../../tests/checks/gluon-quark-reference/README.md)
check separate color coefficients in the linear and helicity bases.
The MadLoop comparisons use color sums at fixed helicity and spin
averages. They compare the double and single poles and the finite terms,
including the imaginary parts. The normalization shift
\(\pi^2 V_{\rm IR,2}/6\) is applied once in the integral backend.
The independent signed data also retain the original finite convention.
Selected replays at twice the scale check the scale logarithms,
including the change due to the power of \(g_s\) at tree level.
