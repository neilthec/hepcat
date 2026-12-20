# A neutral current producing a massive fermion pair

A virtual neutral current can create an on-shell top pair even though
the Z cannot decay to one. Keep the transfer \(s\) independent of
\(M_Z^2\) throughout the spinor reduction. In particular, a Z inside
the loop keeps its physical mass as the collision energy changes.
Supply a conserved current at the other end. This calculation retains
the transverse terms, including the helicity-zero polarization at
timelike \(s\).

Include `model.hpp` and `sm_massive_current.hpp` and link
`hepcat_sm_loop`. Use the elementary constructive model.

```cpp
using namespace hepcat::sm_loop;
hepcat::model sm("models",1,"SM",4);
ew_inputs in;
in.masses.fill(0);
in.masses[0] = 173;
in.mw = 80.419L;
auto z = sew_massive_exchange(sm,"t","Z");
auto a = sew_massive_exchange(sm,"t","A.+");

auto weak = z.left.vertex.latex();
auto mixing = a.right.counterterm.mathematica();
auto x = evaluate_massive_exchange(z,sm,500.L*500,in);
auto radiation = evaluate_massive_photon_at(*z.photon,sm,500.L*500,in);
```

The photon label specifies the exchanged species. Both chiral ends
are included. The transfer is in \(\mathrm{GeV}^2\) and must exceed
\(4m_f^2\). For an on-shell decay use the
[decay interface](SM-massive-current.md).

## Spinor coefficients

The two primary terms multiply \(\langle q|a|p]\) and
\([q|a|p\rangle\), with \(q\) outgoing and \(p\) incoming along
the fermion line. The second pair multiplies \((p,a)[qp]\) and
\((p,a)\langle qp\rangle\). Here \(a\) is the polarization dyad.
All four coefficients are functions of `LoopS`. In the symbolic
object `left` and `right` contain the `tree`, `vertex`, `momentum`
and `counterterm` expressions. The diagonal photon joining the
fermion pair is stored separately in `photon->vertex`. It includes
the two corresponding external field subtractions.

The numerical result adds those terms once. Each `primary` and
`momentum` in `x.left` and `x.right` gives `tree`, `uv`, `ir` and
`finite` complex coefficients. The counterterms include the
electroweak mixing of the exchanged fields, with the coefficient of
the other neutral current evaluated separately for each chirality.
An individual exchanged end can still have an ultraviolet pole.
To test its cancellation, include the other end, the renormalized
two-point functions and the loops joining the two lines. The photon
field subtraction can also leave an infrared pole in a single end.

## Check the spin and radiation projections

In the pair rest frame, `x.helicities` has four rows, one for each
fermion and antifermion helicity combination. With color summed
and the three timelike polarizations averaged, the example gives
`x.born` equal to 24922.0930 \(\mathrm{GeV}^2\).
The interference `x.single_pole` is \(+24.5022210\)
\(\mathrm{GeV}^2\). The integrated `radiation.real.single_pole`
is \(-24.5022210\) in the same units. The separate finite
real term is \(-47.6117818\) in the common pole convention.
These projections have no incident current, exchange denominator,
flux or two-body phase space. The decay widths in `x` are left
at zero.

The real term includes the entire photon phase space. To change
the subtraction partition pass a fraction in \((0,1]\) after
`in`. For the spin-averaged real square at a fixed point use
`radiative_square_at(*z.photon,sm,s,in,s13,s23)`, where
\(s_{i3}=2p_i\cdot p_\gamma\). This square is averaged over the
three polarizations. A polarized two-beam calculation needs the
angular correlations of the incident current before that average.

The `sm_massive_exchange` regression checks both exchanged species
on top, bottom and muon pairs at 400, 500 and 750 GeV. It compares
the two allowed Z decay limits with the on-shell calculation and
also tests scale dependence, spin sums and the photon partition.
