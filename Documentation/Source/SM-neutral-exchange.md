# Electroweak exchange between two massless fermion ends

Start with the elementary Standard Model. Supply **particle names** for the
fermions. HEPCAT conjugates the second end. Choose `"Z"` or `"A.+"` for a
neutral insertion. The photon label denotes the species and both chiral
coefficients are returned. With a charged insertion the two fermions must
belong to the same doublet in the diagonal mixing model.

```cpp
#include "model.hpp"
#include "sm_neutral_exchange.hpp"
#include <iostream>

void example(const std::string& path) {
    using namespace hepcat::sm_loop;
    hepcat::model sm(path,1,"SM",4);

    auto z = sew_neutral_exchange(sm,"b","Z");
    auto photon = sew_neutral_exchange(sm,"ne","A.+");
    auto w = sew_charged_exchange(sm,"ne","e","W-");
    std::cout << z.left.counterterm.latex() << '\n';
    std::cout << photon.left.vertex.mathematica() << '\n';

    ew_inputs in;
    in.masses.fill(0);
    in.masses[0]=173;
    in.mw=80.419L;
    auto a = evaluate_neutral_exchange(photon,sm,-10000,in);
    auto b = evaluate_charged_exchange(w,sm,-10000,in);
    std::cout << a.left.weak.tree << ' ' << a.left.weak.finite << '\n';
    std::cout << b.left.tree << ' ' << b.left.finite << '\n';
}
```

Use the same model at both steps. The charged masses are in GeV.
The invariant \(s=(p-q)^2\) is signed and in GeV squared, with
\(p\) entering and \(q\) leaving the line. Both are null. A timelike
current takes \(s+i0\). A spacelike current uses the real value of
\(\log(\mu^2/|s|)\). Zero transfer is excluded. `LoopS` in the
symbolic formula stands for this transfer. Each internal vector retains
its own squared mass. This distinction matters even when a vector
has the same species as the external current.

The example above gives a zero neutrino photon tree and a finite
left coefficient of \(0.00170832148\). The photon can join either
a charged lepton pair or a charged vector pair on the neutrino line.
The right coefficient vanishes. For the W the tree and finite
coefficients are \(0.461905386\) and \(-0.00509397967\). These are
individual pieces of an exchange. Their values depend on the continuation
and subtraction used for the other pieces.

To include an additional massive field in the charge subtraction at the
Z pole, pass a list such as `{"b"}` after the inputs to `evaluate_neutral_exchange`.
Use the same subtraction at the [massive end](SM-massive-exchange.md).

## Combining the ends

With \(a\) the transverse two-component insertion, the neutral left
and right coefficients multiply \(\langle q|a|p]\) and
\([q|a|p\rangle\). A W has just the first product. Each symbolic
end contains a tree, vertex and counterterm. Each neutral end also
keeps the diagonal photon exchange and its external fermion shifts
in three separate electromagnetic terms. The couplings include \(e\).

* For neutral exchange use `.left` and `.right`. The tree is
  `.weak.tree`. Add `.photon_single` to `.weak.ir` and
  `.photon_finite` to `.weak.finite`, retaining `.photon_double`
  separately.
* For charged exchange use `.left` directly, including `.left.ir`,
  and keep `.double_coefficient`. The electromagnetic correction
  is already included.
* Retain `.uv` until the remaining products have been added.
  The two current ends carry one half of the diagonal vector-field
  shift each. For an inserted Z the mixing term is
  \(eQ_f\,\delta Z_{AZ}/2\), and for an inserted photon it is
  \(g_i^Z\,\delta Z_{ZA}/2\) for chirality \(i\). Include the
  [renormalized two-point function](SM-ew.md) between the two
  tree ends. The box products connect the fermion lines directly.

The decay-specific rows and widths in the result are zero placeholders.
A single exchange end has no separate physical rate. For the [on-shell
decay](SM-ew-current.md) call `evaluate_neutral_current` with a Z
formula or `evaluate_charged_current` with a W formula. Those functions
include the corresponding real emission. For massive external fermions
see the [massive decay calculation](SM-massive-current.md).

## Why the W pole has to be treated separately

Consider the photon joined to the W and the massless fermion.
In `LoopC0[0,s,0,0,0,w]` the squared mass \(w=M_W^2\) is independent
of \(s\). The scalar denominator on the parameter triangle is
\(y(w-sx)\). Integrating \(y\) first and removing
\((4\pi)^\epsilon/\Gamma(1-\epsilon)\) gives
\[
 \frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)}{w\epsilon}
 \left(\frac{\mu^2}{w}\right)^\epsilon
 \int_0^1 \frac{(1-x)^{-\epsilon}\,dx}
 {(1-rx)^{1+\epsilon}},\qquad r=(s+i0)/w.
\]
For \(s\ne w\) the result through order zero is
\[
 \frac{1}{s}\left[-\frac{\log(1-r)}{\epsilon}
 +\operatorname{Li}_2(r)+\log^2(1-r)
 -\log\frac{\mu^2}{w}\log(1-r)\right].
\]
The apparent \(1/s\) cancels at zero transfer for \(w>0\).
For \(|s|<w/8\) the evaluator sums the series for
\(-\log(1-r)/r\) and \(\operatorname{Li}_2(r)/r\). Both start with
one, so the triangle at \(s=0\) is
\[
 \frac{1}{w}\left[\frac{1}{\epsilon}+1+\log\frac{\mu^2}{w}\right]
 + O(\epsilon).
\]
The regression checks both mass orderings at zero and on either side.
This limit concerns the scalar integral alone. The full massless exchange
still requires a nonzero invariant.

At \(s=w\), integrate \((1-x)^{-1-2\epsilon}\) before expanding.
This introduces an additional pole. The coefficient of
\(1/\epsilon^2\) is then \(-1/(2w)\). Taking the limit of the finite
term above misses that pole.

The [exchange regression](../../tests/checks/sm-neutral-exchange.cpp)
checks both orderings of this triangle against
[OneLOop](https://arxiv.org/abs/1007.4716), calling
`olo_c0(result,0d0,s,0d0,0d0,0d0,w,mu)` with
\(w=(80.419\,\mathrm{GeV})^2\) and \(\mu=91.188\,\mathrm{GeV}\).
It also tests the spacelike continuation, scale variation of the
complex Laurent coefficients, both charged orientations, and the UV
cancellation between the two members of a light doublet. The decay
regression checks the on-shell limit independently against MadLoop.
