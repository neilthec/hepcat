# Massless final-state QCD subtraction

`sm_dipoles.hpp` implements the final-final dipoles of
[Catani and Seymour, hep-ph/9605323](https://arxiv.org/abs/hep-ph/9605323),
Eqs. (5.2) through (5.9), (5.32) through (5.34) and (7.26).
The source is colorless. Supply all outgoing massless colored particles in
physical kinematics, omitting any colorless particles. The latter keep their
momenta under the map. The implementation needs the color and polarization
correlations of the reduced Born amplitudes. The same kernels generate
symbolic HEPCAT expressions and numerical weights.

## The integrated insertion

For a color singlet producing a quark, antiquark and gluon, the squared Born
amplitude `born` fixes all three correlations by color conservation.

```cpp
#include "sm_dipoles.hpp"
namespace d = hepcat::sm_loop::dipoles;
std::vector<d::parton> legs{d::parton::quark, d::parton::antiquark, d::parton::gluon};
auto formula = d::integrated_formula(legs, 5, 3);
auto single = formula.single_pole.latex();
auto finite = formula.finite.mathematica();

std::vector<d::pair> pairs{{0,1,s12, born/6}, {0,2,s13,-3*born/2},
                           {1,2,s23,-3*born/2}};
auto insertion = d::integrated(legs, pairs, born, mu2);
auto poles = d::virtual_poles(legs, pairs, born, mu2);
```

The numerical indices start at zero. In formulas `B12` denotes the signed
correlation between the first two legs and `s12` their positive invariant.
An `x` separates the labels for lists of ten or more legs. The Born weight
and every $B_{ik}=\langle M|T_i\cdot T_k|M\rangle$ include the same sums,
averages and couplings. Supply one entry per unordered pair $i<k$, including
zero correlations. The code checks $\sum_{k\ne i} B_{ik}=-C_i B$. For four
or more legs this identity alone generally leaves undetermined correlations.

The Laurent coefficients multiply
$\alpha_s(4\pi)^\epsilon/[2\pi\Gamma(1-\epsilon)]$. With
$L_{ik}=\log(\mu^2/s_{ik})$ the integrated dipoles give

$$
-\sum_{i<k} B_{ik}
\left[
\frac{2}{\epsilon^2}
+\frac{g_i+g_k+2L_{ik}}{\epsilon}
+f_i+f_k+(g_i+g_k)L_{ik}+L_{ik}^2
\right].
$$

For fundamental quarks $T_R=1/2$ and $C_A=N_c$. The coefficients are

$$
g_q=\frac32,\quad f_q=5-\frac{\pi^2}{2},\qquad
g_g=\frac{11}{6}-\frac{n_f}{3N_c},\quad
f_g=\frac{50}{9}-\frac{\pi^2}{2}-\frac{8n_f}{9N_c}.
$$

These include the $1/2$ identical-gluon weight and the sum over active
massless quark flavors. The virtual interference has opposite poles.
`virtual_poles` takes twice the real part of `massless_virtual_poles`.
Its zero finite entry is a placeholder. The finite virtual coefficient
must come from the loop amplitude.

## The real counterterm

`subtractor(legs, alpha_s, evaluate)` enumerates each allowed pair of daughters
and each distinct colored spectator. Use `leg{type, flavor, p}` with the
same integer flavor for the quark and antiquark. For each channel the callback
`evaluate(const channel& c)` returns `correlations{Bik, Blinear}` computed on
`c.reduced`. The mapped parent and spectator are at `c.ii` and `c.kk` there.
Use `std::nullopt` for the second entry for a quark parent. A gluon parent
requires both entries, even if the corresponding Born amplitude vanishes.

With $s_{ij}=|\langle ij\rangle|^2$, $y=s_{ij}/(s_{ij}+s_{ik}+s_{jk})$,
$z=s_{ik}/(s_{ik}+s_{jk})$ and $w=1-z$, the mapped momentum dyads are

$$
P=p_i+p_j-\frac{y}{1-y}p_k,\qquad K=\frac{p_k}{1-y}.
$$

The unit linear polarization in `c.momenta.polarization` is

$$
a=\frac{w p_i-z p_j+(z-w)yK}{\sqrt{s_{ij}zw}} .
$$

This dyad is orthogonal to both $P$ and $K$. Contract the gluon parent with
$a$ to obtain $B^\parallel_{ik}$. Alternatively use
`linear_color(c.momenta, plus, minus, Bik, mixed)` with the circular
polarization dyads contracted into the amplitudes and
`mixed` equal to $\langle M_+|T_i\cdot T_k|M_-\rangle$.
The relative phase matters in a fixed splitting plane.

`local_formula` writes a single dipole in terms of `Bik`, `Blinear`,
`zi`, `zj`, `y`, `sij` and `alphaS`. `local` evaluates it for a particular
map. The returned local weight includes $\alpha_s$ and is subtracted
from the real squared amplitude. Apply the usual identical-particle
phase-space factor to the labeled event. For a differential observable,
weight each dipole by the observable on its own reduced event. Weight
the real matrix element by the observable on the original event.

## Checks and limits

`tests/checks/sm-dipoles.cpp` checks the quark channel against the
finite real remainder and virtual interference in `sm_current.hpp`.
It checks both gluon kernels against independently contracted daughter
helicities at four azimuths, and tests multiple spectators, flavor selection,
signed colors and changes of scale. Passing
`tests/checks/open-madloop/gluon.csv` as the first argument checks the
double and single interference poles of $Z\to u\bar u g$ against MadLoop
at three kinematic points and three scales. The local counterterm and the
finite virtual remainder for that three-jet process are separate calculations.
Massive emitters, colored initial states and parton-distribution
counterterms are outside this interface.
