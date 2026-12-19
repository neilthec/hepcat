# Fermion contributions to gauge-boson two-point functions

Use `fermion_vacuum` to calculate the transverse photon, photon-Z and gluon
two-point coefficients from a charged quark or lepton. The three entries
share the same closed spinor product. HEPCAT reads the photon and Z
couplings and, for quarks, the gluon coupling from the elementary Standard
Model. For the W and Z self-energies, including longitudinal terms and
massless neutrinos, see the weak-current example below. Neither a higher-point amplitude file nor a reference model enters
the calculation.

## A top loop at the Z mass

This example supplies the same input scheme as the numerical check.
Masses and the scale are in GeV and the momentum invariant is in GeV squared.
Include `model.hpp` and `sm_vacuum.hpp` and link `hepcat_sm_loop`.

```cpp
hepcat::model sm("models", 1, "SM", 3);
const hepcat::sm_loop::vacuum_parameters input{
    91.1876L, 1/137.035999084L, .118L, 91.1876L, 80.4L
};
const auto result = hepcat::sm_loop::fermion_vacuum(
    sm, "t", 173, input.mz*input.mz, input);
const auto photon = result.photon.zero_subtracted;
const auto mixing = result.photon_z.zero_subtracted;
const auto gluon = result.gluon.zero_subtracted;
```

The values of `photon`, `mixing` and `gluon` are respectively
0.0000591457680493, 0.0000216669780445 and 0.000358650649168.
All three are real below the top pair threshold. The gluon coefficient
multiplies the color delta. A lepton has zero gluon contribution.

The parameters in order are the dimensional regularization scale,
the electromagnetic and strong fine structure constants and the Z and W
masses. HEPCAT sets the cosine of the weak angle to the W to Z mass ratio.
Use a positive fermion mass, real momentum invariant and the particle
name in the first column of the model amplitude row. A single call
includes both particle and antiparticle. To include several flavors, sum
their coefficients once per flavor. The last optional argument is the
quadrature order, which defaults to 96.

## What the coefficients mean

We use the sign convention of the [QED loop example](QED-one-loop.md).
The correction to photon exchange is $-\Pi$. With
$D=4-2\epsilon$ the bare coefficient is

$$
\Pi(p^2) = \texttt{pole}\,(1/\epsilon - \gamma_E + \log 4\pi)
             + \texttt{finite} + O(\epsilon).
$$

The two momentum links and the closed-fermion sign give a positive
$x(1-x)$ after the loop momentum shift. Projecting the two external
spinor insertions onto the same null dyad eliminates the mass product
and the angular average. The two possible spinor ends give equal
vector traces and opposite axial traces. Their sum gives

$$
\Pi(p^2)=\frac{8w}{16\pi^2}\int_0^1 dx\,x(1-x)
\left[\frac{1}{\epsilon}-\gamma_E+\log 4\pi
+\log\frac{\mu^2}{m^2-p^2x(1-x)-i0}\right] .
$$

Here $w$ is $N_c e^2 Q_f^2$ for the photon,
$N_c e^2 Q_f(T_3-2Q_f s_W^2)/(2s_W c_W)$ for an ordered pair of
photon and Z currents and $g_s^2/2$ for a quark contribution to the
gluon coefficient. The factor $1/2$ comes from the trace of two
fundamental color generators.

* `pole` is $w/(12\pi^2)$.
* `finite` includes the scale logarithm and the upper-rim imaginary part.
* `zero_subtracted` gives $\Pi(p^2)-\Pi(0)$ without subtracting two
  nearly equal numerical results.
* `spectral` is $\operatorname{Im}\Pi(p^2)/\pi$. Above threshold this
  equals the pole coefficient times
  $\sqrt{1-4m^2/p^2}\,(1+2m^2/p^2)$.

The photon subtraction fixes its normalization at zero momentum.
For photon-Z mixing and the gluon, the same difference is a convenient
comparison quantity. A full renormalization prescription still needs
the other two-point functions, gauge contributions and parameter
counterterms. The function excludes massless fermions because their
subtraction at zero is singular. The perturbative quark calculation
also omits low-energy hadronic effects.

## W and Z self-energies

The Z couples differently to the two spinor ends. Its axial coupling
survives twice on the same loop. The W can also join two different
masses, for instance the bottom and top quarks. A single transverse
coefficient is insufficient in both examples.

Use the same model and parameters as above. Supply the down-type flavor
first for the charged current. In model 1 the allowed pairs are
`("d","u")`, `("s","c")`, `("b","t")`, `("e","ne")`, `("m","nm")` and
`("l","nl")`. The reader checks the chiral spinor products and the
normalizations of both conjugate charged amplitudes. It rejects a
pair if the model does not supply the two vertices.

```cpp
const auto zz = hepcat::sm_loop::fermion_zz(
    sm, "t", 173, input.mz*input.mz, input);
const auto ww = hepcat::sm_loop::fermion_ww(
    sm, "b", "t", 4.2L, 173, input.mw*input.mw, input);
const auto lepton = hepcat::sm_loop::fermion_ww(
    sm, "e", "ne", .0005L, 0, input.mw*input.mw, input);
const auto neutrino = hepcat::sm_loop::fermion_zz(
    sm, "ne", 0, input.mz*input.mz, input);
```

For two insertions $a,b$ write $(a,b)=\mathrm{tr}(a\,\mathrm{adj}\,b)/2$
and $s=p^2$. We return `transverse` and `longitudinal` of mass dimension
two, denoted by $T$ and $L$. Our signs follow from

$$
\Pi(a,b)=-(a,b)T+(a,p)(b,p)C, \qquad T=sC-L .
$$

Thus a unit spatial probe in the rest frame gives $T$ and a unit time
probe gives $L$. To recover the vector result for a conserved current
divide $T$ by $s$. Let $g_L$ and $g_R$ be the two chiral couplings in
units of the electromagnetic coupling. With $w=N_c\alpha/(4\pi)$ set

$$
A=\frac{g_L^2+g_R^2}{2},\qquad B=g_Lg_R,\qquad
M^2=(1-x)m_1^2+x m_2^2,\qquad
D=\frac{1}{\epsilon}-\gamma_E+\log 4\pi+
\log\frac{\mu^2}{M^2-sx(1-x)-i0}.
$$

The two momentum links give equal chiral couplings at the two insertions.
Two mass links give opposite chiral couplings. Keeping the angular
integral in $4-2\epsilon$ dimensions until after reduction gives

$$
C=8w A\int_0^1 dx\, x(1-x) D,\qquad
L=4w\int_0^1 dx\, (A M^2-Bm_1m_2)D .
$$

For equal masses and equal couplings $L$ vanishes. For a neutrino
loop both masses vanish and the dimensionless $C$ has a singularity
at zero momentum. The dimensionful coefficients have well-defined
limits $T(0)=L(0)=0$.

At the specified scale the top Z loop gives finite parts
$(T,L)=(175.81846,-185.76232)$ in GeV squared. The bottom-top W
loop gives $(76.94236,-82.55870)$ in the same units. In these channels
`zero_subtracted` is a difference of finite parts. A scale-dependent
term proportional to $s$ survives in $T$. An on-shell treatment of
the weak bosons requires the full set of diagrams, mass and field
counterterms and a choice of tadpole prescription.

## Reproducing the checks

From the repository root, run

```sh
b=tests/results/sm-vacuum
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" -j2 --target test_sm_vacuum
"$b/test_sm_vacuum" models
```

The [test](../../tests/checks/sm-vacuum.cpp) compares all nine
charged species to a once-subtracted dispersion integral at spacelike,
zero and timelike momentum, including the pair threshold. It checks
the low-energy slope, the high-energy logarithm, a change of scale and
a sign change of the neutral vector coupling. It independently compares
one charged species with the QED sewing and dispersion routines and
their on-shell pair cut.

For the twelve Z and six W contributions the test compares both
coefficients with the on-shell two-body spin sums. It also integrates
the spectral densities for $C$ and $L$ with one subtraction each
for every pair having a positive threshold. Differences between
two invariants eliminate the unknown constant in $C$. The massless
neutrino comparison uses its analytic logarithm.
