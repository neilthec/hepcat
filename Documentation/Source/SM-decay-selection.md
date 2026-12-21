# Spin selection in two-body decays

Before integrating a one-loop product, HEPCAT can test whether any
polarization of the parent can couple to the physical daughter states.
This test uses the [constructive model](../../models/prtcls1.mdl).
It preserves the declared fermion masses and chiralities.

## Example

~~~cpp
#include "model.hpp"
#include "sm_decay_selection.hpp"
#include <iostream>

int main() {
    const hepcat::model sm("models",1,"SM",4);
    const auto a = hepcat::sm_loop::select_decay(sm,"Z","G","G");
    if (a.zero) std::cout << a.zero->mathematica() << '\n';
    for (const auto& h : a.states)
        std::cout << h.first << ' ' << h.second << ' '
                  << (h.rule == hepcat::sm_loop::decay_rule::allowed) << '\n';
}
~~~

Link with `hepcat_sm_loop` and run at the checkout root. Supply a parent
and **two outgoing daughters**, in that order. Use `A` and `G`
without helicity suffixes. The routine keeps both transverse states
of each massless vector. It crosses the two daughters when counting
proper sewing products. `products` is the count before projection.
An empty product list, a closed or threshold decay, and an unsupported
particle label are errors.

Each row in `states` gives twice the two outgoing helicities. If every
row is forbidden, `zero` contains the exact amplitude zero with the
three mass rules in the requested order. This zero applies to the
complete on-shell decay, including every Laurent coefficient.
If at least one row survives, `zero` is empty. That amplitude still
requires calculation.

## Rotation about a daughter momentum

Work in the rest frame of the parent of spin $J$. Take the first
daughter along the positive spin axis and the second along the
negative axis. The spin projection of the final state is
$M=\lambda_1-\lambda_2$. Rotational invariance requires
$M=-J,-J+1,\ldots,J$. HEPCAT checks this condition using integers
$2\lambda_i$ and $2J$.

For $h\to\nu\bar\nu$, model 1 permits only
$(\lambda_1,\lambda_2)=(-1/2,+1/2)$. This would require a scalar to
have $M=-1$. In spinor notation a mixed bracket requires an odd
chain of momenta between the two fermions. With just the two null
momenta $p$ and $q$, the identities
$p\bar p=q\bar q=0$ and $p\bar q p=2(p\cdot q)p$ reduce every
such chain to a multiple of $p$ or $q$. Each remaining bracket
$\langle p|p|q]$ or $\langle p|q|q]$ vanishes. This holds separately
for all three flavors and for nonzero charged partner masses.
A massive neutrino or additional external chiral states would
require a fresh spin analysis.

## Exchanging identical bosons

Equal helicities give $M=0$. A half-turn interchanges the two
momenta. On the parent spin state it acts by $(-1)^J$. For equal
helicities the exchanged bosons must be symmetric, so an odd
integer $J$ cannot contribute if the remaining labels are also
symmetric. The implementation applies this step to identical
color singlets or two identical octets from a color singlet.
The singlet tensor of the octets is proportional to $\delta^{ab}$.
An antisymmetric color state would change this argument.

For $Z\to\gamma\gamma$ and $Z\to gg$, opposite helicities have
$|M|=2$ and equal helicities violate exchange symmetry. This is
the Landau-Yang selection rule. For $h\to\gamma\gamma$ and
$h\to gg$ both equal-helicity assignments survive.

The projected zero supplies no off-shell continuation. In particular,
the unrestricted product with a timelike neutral current may contain
a longitudinal part. Keep that product when evaluating exchange.
The same restriction applies if either daughter is virtual.

## Regression

The [C++ test](../../tests/checks/sm-decay-selection.cpp) covers all
39 open candidate decays in the [model 1 inventory](../../tests/SM-1-loop-inventory/).
Five are excluded by the two rules.

| Decay | Proper products before projection | Daughter helicity pairs | Surviving pairs |
|---|---:|---:|---:|
| $h\to\nu_e\bar\nu_e$ | 3 | 1 | 0 |
| $h\to\nu_\mu\bar\nu_\mu$ | 3 | 1 | 0 |
| $h\to\nu_\tau\bar\nu_\tau$ | 3 | 1 | 0 |
| $Z\to\gamma\gamma$ | 23 | 4 | 0 |
| $Z\to gg$ | 12 | 4 | 0 |

The test also contracts exact two-component spinor products in the
parent rest frame. For the vector decays the two transverse matrices
$e,f$ are off diagonal. The traceless axis matrix $n$ obeys $n^2=1$
and anticommutes with each of them. For parent polarization $D$,
the traces reduce to $\mathrm{Tr}(D e f n^k)$ and
$\mathrm{Tr}(D n)\mathrm{Tr}(e f n^k)$ for $k=0,1$.
Their symmetric sums under $(e,f,n)\mapsto(f,e,-n)$ vanish.
The test checks both orderings and the symmetric gluon trace.
These identities test the physical projection. They do not compare
individual loop integrals with a second calculation.
