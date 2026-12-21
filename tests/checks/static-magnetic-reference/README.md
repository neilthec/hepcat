# Static electromagnetic moments of the charged fermions

This Feynman calculation checks the finite Pauli form factor at zero
momentum transfer, normalized to the tree charge $eQ$. For a stable
point particle it is $F_2(0)=(g-2)/2$. For quarks the numbers refer to a
perturbative parton vertex. In particular the top is treated on the real
mass shell with zero widths. Its imaginary part is a discontinuity of
that vertex, not a measurement of a stable-particle magnetic moment.

Run from this directory with Python 3 and mpmath.

~~~sh
python3 -B moments.py | cmp - reference.csv
~~~

The script takes the independent parameters from ../../../models/vars1.mdl
and uses the diagonal charged-current pairings of model 1. The lepton
partners are massless. $M_Z=M_W/c_W$, $v=2 M_W s_W/e$ and
$c_W^2=1-s_W^2$. No HEPCAT amplitudes or output enter the calculation.
Each entry in the CSV already includes its coupling and charge factors.
The two ew columns include the photon and exclude the gluon. Add the
gluon column once for the full one-loop electromagnetic correction.

## Reference calculation

We use the Feynman parameter representation of the Pauli projection.
For the conventional vector and associated scalar pieces see
[Lynch, Eqs. (3.6) and (3.7)](https://arxiv.org/pdf/hep-ph/0108081#page=18).
In a Feynman-gauge calculation these pieces include the would-be
Goldstone bosons. The charged boson attachment also includes mixed
vector and scalar terms. They belong to this independent reference.
HEPCAT sews physical spin states. The comparison of interest is the
total for each exchanged species, including both photon attachments for
charged exchange.

Write $C=1/(8\pi^2)$ and $m$ for the external mass. The direct photon
and gluon pieces are $C e^2 Q^2$ and $C (4/3) g_s^2$, respectively,
with the latter present only for quarks. For a boson of mass $M$ and an
internal fermion of mass $n$ define

$$
r=m^2/M^2,\qquad p=n^2/M^2,\qquad
I[N]=\int_0^1\frac{N(x)\,dx}{1-x+p x-r x(1-x)-i0}.
$$

For neutral exchange $n=m$. For the Higgs and $Z$ the projections give

$$
F_2^h=C r (m/v)^2 I[x^2(2-x)],
$$

$$
F_2^Z = C r \left(\frac{e}{s_W c_W}\right)^2
\left[
(T_3/2-Qs_W^2)^2 I[2x^2(1-x)]
+(T_3/2)^2 I[2x(1-x)(x-4)-4r x^3]\right].
$$

For the charged exchange $n$ and $Q_n$ refer to the partner. With
$u=1-x$, the two columns labelled by fermion and vector are the two
terms, in order, in

$$
F_2^W = \frac{C r e^2}{4s_W^2}
\left[\frac{Q_n}{Q}I[2x(1-x)(x-2)+x^2((1-x)(r+p)-2p)]
+\frac{Q-Q_n}{Q}I[2u^2(1+u)-ux(u(r+p)-2p)]\right].
$$

We checked this representation against the closed scalar and vector
loop functions in [Yu and Zhou, Eqs. (6) through (10) and (21) through
(24)](https://arxiv.org/pdf/2106.11291). Their external charge is
$-1$, so use $q=-(Q-Q_n)/Q$ for their vector charge. The combination
in brackets is $(1+q)I_f-q I_W$. Their even vector function in
Eq. (24) fixes the two integrals separately by taking $q=0$ and
$q=-1$. It suffices because the two squared couplings of a pure left
current are equal. We take the $p\to0$ limit analytically for the
neutrino. The neutral vector, axial and Higgs integrals are checked
individually as well. At small equal mass ratios the fermion, vector,
neutral vector and neutral axial integrals approach $-4/3$, $5/3$,
$2/3$ and $-10/3$ in that order. The script checks the limits at
$r=p=10^{-40}$.

Only the top has $r>(1+\sqrt p)^2$. With $D=1-x+p x-rx(1-x)$ the
real part is the principal value and the imaginary part is

$$
\operatorname{Im} I[N] = +\pi\sum_{D(x_i)=0,\ 0<x_i<1}
\frac{N(x_i)}{|D'(x_i)|}.
$$

The code subtracts the two simple poles, integrates the linear remainder
and restores the logarithms. It also integrates the original expression
on $z=x-i x(1-x)D'(x)/4$, which passes both poles with
$\operatorname{Im}D(z)<0$. The logarithm of a negative real argument
in the closed function of Eq. (10) uses $\log(-a+i0)=\ln a+i\pi$.
The checks require relative agreement to $10^{-34}$ before rounding
the entries to 22 significant digits.

## Proposed independent MadLoop test

The real on-shell decay $f\to f\gamma$ has no nonzero phase space.
For a future numerical check one can instead couple a distinguishable
charged spectator to a spacelike photon and isolate the vertex on the
target in elastic scattering. Use the Breit frame with longitudinal
spin quantization. Extract the spin-conserving electric and transverse
spin-flip magnetic projections, averaging parity partners to remove the
parity-odd current. Normalize each one-loop projection to its own Born
amplitude and retain the complex interference. With
$\tau=-q_{\rm transfer}^2/(4m^2)$ their difference is
$G_M-G_E=(1+\tau)F_2$. This cancels the common charge and soft terms.
One must check convergence with decreasing $\tau$ and increasing
precision before taking the static limit, especially for light charged
particles. The CSV is a Feynman parameter reference only. No MadLoop
comparison is claimed here.
