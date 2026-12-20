# QCD subtraction with massless incoming partons

`sm_initial.hpp` applies the massless dipoles of
[Catani and Seymour](https://arxiv.org/abs/hep-ph/9605323), sections 5, 8
and 10. The input consists of positive-energy two-component momentum dyads
and reduced Born correlations. The same kernels generate numerical weights
and symbolic HEPCAT expressions.

## Real emission

List the incoming colored legs first, then the outgoing colored legs.
Use the physical flavor on each beam. Supply all outgoing colorless
momenta, including massive ones. The initial-initial map changes the
momenta of the entire recoil system. A colorless incoming beam is omitted.

```cpp
#include "sm_initial.hpp"
namespace d = hepcat::sm_loop::dipoles;
namespace isr = hepcat::sm_loop::initial;
using p = d::parton;

// u U -> Z g. The single color structure fixes B_12 = -C_F B.
isr::event point{{{p::quark,1,pa}, {p::antiquark,1,pb}, {p::gluon,0,pg}},
                 2, {pZ}};
auto D = isr::subtractor(point, alpha_s, [&](const isr::channel& c) {
    auto B = born_uU_Z(c.reduced);  // squared Born on this mapped event
    return d::correlations{-4.L*B/3, std::nullopt};
});
auto RminusD = real_squared - D;
```

For an observable, evaluate its measurement on each mapped event inside
the callback and on the original event in the real term. Keep the same
real-event flux and symmetry convention throughout the local subtraction.
The real and reduced Born weights include their own incoming spin and
color averages. `i,j,k` are the original emitter, emitted leg and spectator.
Removing `j` gives the parent and spectator at `ii,kk` in `reduced.colored`.
The code enumerates each final pair once and also considers every allowed
incoming splitting. In the latter, `transition::gq` means an incoming gluon
becomes a quark or antiquark after crossing the emitted fermion. For final
emitters, `qq` means a same-flavor quark and antiquark.

Use signed $B_{ik}=\langle M|T_i\cdot T_k|M\rangle$ with the crossed color
charges. A gluon parent also needs the correlation in the linear polarization
defined by the splitting. If the Born amplitudes use circular polarizations,
the second entry of the callback result is

```cpp
auto linear = d::linear_color(c.momenta, plus, minus, Bik, mixed);
return d::correlations{Bik, linear};
```

Here `mixed` is the interference $\langle M_+|T_i\cdot T_k|M_-\rangle$
with the same averages as $B_{ik}$. Keep its phase and pass the polarization
dyads actually used in the amplitudes. When an entire Born channel vanishes,
return `{0,0}`.

For example, write $s_{ij}=2(p_i,p_j)>0$. With two incoming colored
legs $i,k$ and emitted $j$, the map sends $p_i$ to $x p_i$ with
$x=1-(s_{ij}+s_{jk})/s_{ik}$. Define $K=p_i+p_k-p_j$ and
$P=x p_i+p_k$. Since $K^2=P^2$, the following transformation preserves
every recoil mass and takes the total recoil from $K$ to $P$.

$$
q' = q-2\frac{(q,K+P)}{(K+P)^2}(K+P)+2\frac{(q,K)}{K^2}P .
$$

For a quark emitting a gluon, the initial-initial subtraction term is

$$
D=-\frac{8\pi\alpha_s}{x s_{ij}}B_{ik}
\left(\frac{2}{1-x}-1-x\right).
$$

For a final spectator replace the denominator $1-x$ inside the parentheses
by $1-x+u$, with $u=s_{ij}/(s_{ij}+s_{ik})$ and $x=1-s_{jk}/(s_{ij}+s_{ik})$.
The complementary final-initial dipole restores the full soft factor. Its
symbolic variable `zi` is $s_{ik}/(s_{ik}+s_{jk})$, with $k$ now incoming.
For final-final terms see [the final-state kernels](SM-dipoles.md).

## Integrated terms

Use `d::integrated` for the Laurent coefficients of the integrated insertion
$I$. Supply absolute pair invariants and signed Born color correlations.
The finite $\overline{\mathrm{MS}}$ terms $K+P$ require a convolution on
each beam, summed over all allowed reduced flavors. This example shows a
single $g\to q$ contribution. For $g\to q$ include antiquarks and
sum the active flavors explicitly. The argument `nf` counts flavors for
the loop and endpoint terms.

```cpp
auto k = isr::pdf_kernels(isr::transition::gq,x,nf);
auto wx = isr::pdf_weights(types,2,0,pairs_x,Bx,muF2,nf);
auto w1 = isr::pdf_weights(types,2,0,pairs_one,B1,muF2,nf);
auto integrand = isr::convolution(k,wx,w1);
auto symbolic = isr::pdf_formula(isr::transition::gq,nf);
auto regular = symbolic.kbar.regular.latex();
auto local = isr::local_formula(isr::topology::initial_final,
                                isr::transition::gq).mathematica();
```

Here the reduced Born beam is leg 0. Use the rescaled kinematics for the
invariants in `pairs_x`. Multiply both the Born and correlated weights
by the flux, PDF, phase-space Jacobian and observable appropriate at each
node. Each distribution acts on a weight $F$ by integrating
$R(x)F(x)+S(x)[F(x)-F(1)]+D F(1)$ over $0<x<1$, where $R,S,D$ are the
`regular`, `plus` and `delta` entries. Below threshold set `wx` to
`isr::weights{}` and keep the endpoint weight. Multiply the result by
$\alpha_s/(2\pi)$. These kernels require the caller to provide the
measurement, underlying Born correlations, PDFs and integration.

## Checks

`tests/checks/sm-initial.cpp` checks the 14 recoil and flavor kernels,
mixed initial-final soft limit, polarization gauge shifts, quark number
and momentum sum rules. It crosses the two-component real-emission
transition to $u\bar u\to Zg$ and $ug\to Zu$ and compares with the
[MadGraph tree values](../../tests/checks/initial-madgraph/README.md).
With $z=M_Z^2/s$, $b=2(p_{\rm beam\,2},p_{\rm emitted})$ and the
squared vector plus axial coupling factored out, the two finite remainders
in units of $4\pi\alpha_s/N_c$ are $-4C_F$ and $2z+b/s$.

Combining their angular integrals with $I$, the virtual interference and
$K+P$ gives both inclusive NLO Drell-Yan coefficient functions. The test
compares their first five moments at three factorization scales with
[Bolzoni, Eqs. (57) and (58)](https://arxiv.org/abs/0709.2826).
These checks cover massless colored legs. Massive colored spectators
and massive quark splitting kernels require different maps.
