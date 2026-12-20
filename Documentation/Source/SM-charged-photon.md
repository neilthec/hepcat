# Photon emission from a massive charged current

Use `sew_charged_photon` for a W decay or for a heavy fermion
decaying to another fermion and a W. Specify the particle names on the
fermion line and the all-incoming W label in the model. The last argument
selects the crossed decay. The W is on shell in either case.

```cpp
#include "model.hpp"
#include "sm_charged_photon.hpp"
#include <iostream>

using namespace hepcat::sm_loop;
void example(const std::string& models) {
    hepcat::model sm(models,1,"SM",4);
    auto tau = sew_charged_photon(sm,"nl","l","W-",false);
    auto top = sew_charged_photon(sm,"b","t","W+",true);
    std::cout << top.born.latex() << '\n';
    std::cout << top.square.mathematica() << '\n';
    std::cout << top.real.remainder_density.latex() << '\n';

    ew_inputs in;
    std::cout << radiative_square(tau,sm,in,500,700) << '\n';
    std::cout << radiative_square(top,sm,in,500,-1200) << '\n';
    auto r = integrate_photon(top,sm,in);
    std::cout << r.single_pole << ' ' << r.finite << '\n';
}
```

Use \(X=2(p_f,k)\) and \(Y=2(p_{\bar g},k)\), with both fermions
outgoing and the photon momentum \(k\) outgoing. For a fermion decay
\(Y=-2(p_{\rm parent},k)\) and \(2(p_W,k)=-X-Y\). The second example
has \(2(p_b,k)=500\) and \(2(p_W,k)=700\), both in \({\rm GeV}^2\).
For symbolic output, set `s13` and `s23` to \(X,Y\), and `LoopS` to
\(M_W^2\) even for the crossed decay.

## Why the charge weight still factors for unequal masses

Write \(P=p_f+p_{\bar g}+k\), \(R=P-k\), and denote the photon
and W polarization dyads by \(a,b\). The product \((u,v)\) is
\(\operatorname{tr}(u\,\overline v)/2\), where the bar denotes the
two-component adjugate. With one chirality shown, the two fermion ends
give the insertions
\[
 N_f=2(p_f,a)b+a\overline k b,\qquad
 N_g=-2(p_{\bar g},a)b-b\overline k a.
\]
The mass terms cancel at each end after moving its momentum to the
external spinor. This uses the respective mass at each end separately.
The opposite chirality gives the conjugate insertions. The W emission
before the longitudinal subtraction gives
\[
 H=2(P,a)b+2(k,b)a-(P+k)(a,b).
\]
Since \((R,H)=-M_W^2(a,b)\), sewing the massive spin sum gives
\[
 H-\frac{R(R,H)}{M_W^2}
 =2\big[(P,a)b+(k,b)a-k(a,b)\big]=N_f-N_g .
\]
The last equality follows by adding \(a\overline k b+b\overline k a\).
In particular, we did not discard a term by assuming that the
unequal-mass fermion current is conserved.

The two charges \(Q_f,Q_g\) are those of the fermion fields before
conjugating the second field, in units of the positive electric charge.
The combined insertion is
\[
 \frac{Q_f N_f}{X}+\frac{Q_g N_g}{Y}
 -(Q_f-Q_g)\frac{N_f-N_g}{X+Y}
 =
 \frac{Q_fY+Q_gX}{X+Y}
 \left(\frac{N_f}{X}+\frac{N_g}{Y}\right).
\]
Thus the equal-charge spin sum from `symbolic_real_transition`
can be multiplied by \(e^2[(Q_fY+Q_gX)/(X+Y)]^2\) before including the
weak couplings. This also preserves the exact radiation zero.
For a W decay the spin and color weight is \(N_c/3\). For the crossed
fermion decay it is \(-1/2\) including the sign from crossing the spin sum.

## Inclusive real correction

`integrate_photon` returns raw Laurent coefficients in the same units
as \(2\operatorname{Re}(\mathcal M_0^*\mathcal M_1)\). Add the two
contributions before multiplying by the two-body phase space. The result
includes all photon energies and angles. Each charged particle needs a
positive mass. A neutral particle can be massless. For entirely massless
daughters the collinear subtraction in `sew_radiative_current` is needed.

Let \(L\) denote the parent mass, \(m,n\) the physical daughter masses,
and \(q_1,q_2\) their physical outgoing charges. The energy variable is
\(x=2E_\gamma/L\) in the parent frame. The other variable \(z\) is the
cosine of the angle between the first daughter and the photon in the
recoiling pair frame. The limits are
\[
 0<x<1-(m+n)^2/L^2,\qquad -1<z<1.
\]
Integrate `real.single_density` and `real.soft_density` over \(z\)
for the soft pole and finite soft term. The latter uses `mu2` for the
squared scale. Integrate `real.remainder_density` over \(x,z\) and add
it to the finite soft term. The numerical routine uses the two angular
moments of the squared charge weight with and without the factor
\((X+Y)^2/(XY)\). The optional fourth argument, a positive fraction at
most one, shifts the soft subtraction boundary without changing the sum.

A check on the soft normalization uses the two daughter rapidities
\(y_1,y_2\) in two-body kinematics and \(G(y)=4(y\coth y-1)\).
With \(B\) the averaged Born square, the pole is
\[
 -\frac{\alpha B}{4\pi}
 \left[(q_1+q_2)\{q_1G(y_1)+q_2G(y_2)\}-q_1q_2 G(y_1+y_2)\right].
\]
Terms containing a neutral daughter's rapidity have zero weight.

The regression in `tests/checks/sm-charged-photon.cpp` checks the
symbolic densities, a separate two-dimensional quadrature, scale
dependence, the radiation zero, and agreement with the massless square
away from singular points. Independent MadGraph points cover
\(t\to bW^+\gamma\), \(W^+\to\nu_\tau\tau^+\gamma\), and
\(W^+\to t\bar b\gamma\) with a reduced top mass of \(25\,{\rm GeV}\)
to open the last channel. Pass the model directory and
`tests/checks/massive-ew-madloop/real.csv` to the executable. It reads
`Wtau.csv` from the same directory.
