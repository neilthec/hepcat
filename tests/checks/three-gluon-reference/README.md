# Three gluons at exactly null complex momenta

[traces.py](traces.py) computes an independent two-component Feynman
reference for the three-gluon color current. All momenta are incoming.
We strip \(f^{abc}\) and use the sign of the model-1 cubic vertices.
The background color current, dimensional regularization at exactly
null invariants and six active flavors in \(\overline{\rm MS}\) are
part of the specification. This is a three-point form factor.
Real on-shell momenta are collinear and give no nonsingular
scattering point for a direct MadLoop test.

## Spin and color

On the square branch let \(\lambda_j=s_j(1,0)^t\),
\(\tilde\lambda_j=v_j/s_j\), where
\[
 (s_1,s_2,s_3)=(1,2,1+i),\qquad
 v_1=(1,0)^t,\quad v_2=(0,2+i)^t,\quad v_3=-v_1-v_2 .
\]
The angle branch interchanges the two spinors. Both brackets are
determinants in the displayed order. Thus \(p_j=\lambda_j\tilde
\lambda_j^t\). The two polarization matrices are
\(\sqrt 2\,r_j\tilde\lambda_j^t/\langle r_j j\rangle\) and
\(\sqrt 2\,\lambda_j\tilde r_j^t/[r_j j]\). We contract by
\(p\cdot e={\rm tr}(p\,{\rm adj}(e))/2\).
The script checks all permutations, both branches and the vanishing
of each term under a longitudinal replacement.

Write
\[
 Y=(e_1\cdot e_2)(p_1-p_2)\cdot e_3+\text{cyclic},\qquad
 F=2(e_1\cdot p_2)(e_2\cdot p_3)(e_3\cdot p_1).
\]
At \(++-\), \(Y=\sqrt{2}[12]^3/([23][31])\).
At \(+++\), \(F=[12][23][31]/\sqrt 2\).
Both hold on the square branch. Exchange brackets and flip spins
for the angle branch. The tree is \(g_sY\).

## Massive trace

For each quark of mass \(m\) set \(L_m=\log(\mu^2/m^2)\) and
\(a=g_s^2/(16\pi^2)\). The two orientations of the closed line
differ by a minus sign and their color trace is \(iT_R f^{abc}\),
\(T_R=1/2\). The script verifies the traces with the eight
fundamental generators.

Write \(\tau(A,B,\ldots)\) for the sum of two alternating traces
\({\rm tr}(A\bar B\cdots)+{\rm tr}(\bar A B\cdots)\) with bars
denoting adjugates. After combining the denominators let
\(k=y p_3-x p_1,\ X=k+p_1,\ Z=k-p_3\). The simplex has \(x,y\ge0\),
\(x+y\le1\). All momentum invariants vanish, so its denominator
mass is exactly \(m^2\). The two numerator integrals are
\[
\begin{split}
 \int dx\,dy\,\big[\tau(e_1,X,e_2,e_3)+\tau(e_1,e_2,Z,e_3)
     +\tau(e_1,e_2,e_3,k)\big]&=-4Y/3,\\
 \int dx\,dy\,\tau(e_1,X,e_2,Z,e_3,k)&=-F/15.
\end{split}
\]
We derive these identically with \(A\bar B+B\bar A=2A\cdot B\)
and repeat the calculation by direct matrix products and a degree-three
simplex quadrature.

The two-mass contribution and the angular average of the remaining
two loop momenta multiply the first line by
\[
 -1+\frac{2(2-D)}D\,(\Delta_{\rm UV}+L_m-1/2)
 =-(\Delta_{\rm UV}+L_m)+O(\epsilon)
\]
in \(D=4-2\epsilon,\ \Delta=1/\epsilon-\gamma_E+\log(4\pi)\).
The second line is multiplied by \(-1/m^2\). The proper correction is
\[
 g_s a T_R\left[\frac43(\Delta_{\rm UV}+L_m)Y
                   +\frac{F}{15m^2}\right].
\]
For the kinetic and cubic field-strength operator conventions compare
[Henning, Lu and Murayama, Eqs. (2.55) through (2.57)](https://arxiv.org/pdf/1412.1837#page=30).
No large-mass extrapolation was made. A quark mass must be nonzero.

## Strict null prescription

The pure-gluon sector has only scaleless integrals after the null
kinematics are imposed. In dimensional regularization the total bare
term is zero. We retain the local UV coefficient and label its negative
IR using the [scaleless integral convention](https://arxiv.org/pdf/hep-ph/9701294#page=8).
The two entries describe a prescribed separation of zero. They are
not independent measurements of an infrared limit.

For an explicit UV calculation see
[Hashimoto et al., Eqs. (18), (21) through (25)](https://arxiv.org/pdf/hep-ph/9406271#page=8).
The logarithmically divergent piece of the background triangle is
the product of three orbital insertions, with the ghost removing two
of the \(D\) components. A single spin insertion has zero trace and
two or more make the triangle UV convergent. The angular average
of two orbital factors and the remaining simplex integral give
\(2Y/3\). The three contact bubbles give \(-8Y\).
Together with the common factor \(C_A/2\) this gives \(-bY\),
where \(b=11C_A/3\). Terms proportional to \(D-4\) multiply the
same scaleless zero. We do not add a finite remainder from one pole
in isolation.

This prescription does not take any leg off shell. In particular the
[singular three-gluon splitting vertex of Bern, Dixon and Kosower,
Eqs. (40) through (43)](https://arxiv.org/pdf/hep-th/0501240#page=14)
contains a \(1/K^2\) enhancement. It is a different limit. The
strictly null form factor does not supply that vertex. The zero-mass
and zero-invariant limits of the quark trace also do not commute.

## Subtraction and tables

Put \(h=4T_R n_f/3,\ H=\sum_m (4T_R/3)L_m\), with \(n_f=6\).
The tree-proportional proper correction is
\(P=a[(h-b)\Delta_{\rm UV}+b\Delta_{\rm IR}+H]\).
In this background normalization the three real on-shell leg factors
contribute \(-3P/2\) and the coupling shift is
\(-a(b-h)\Delta_{\rm UV}/2\). The residual coefficient is
\(-a(b\Delta_{\rm IR}+H)/2\). A scheme decoupling all massive
quarks would shift it by \(+aH/2\). Neither shift affects \(F\).

[flavors.csv](flavors.csv) contains the 12 proper quark contributions.
The kinetic columns multiply the full tree. The last column multiplies
the three-bracket product, including the coupling and normalization
in the coefficient. [reference.csv](reference.csv) contains 32 complex
values at \(\mu=M_Z,2M_Z\) with the couplings held fixed. The first
pair of columns after the helicities gives the Born amplitude.
The three proper pairs are the UV, IR and finite virtual coefficients.
The last three pairs are the corresponding coefficients after the
shifts, excluding the tree.

Run from this directory with Python 3, SymPy and mpmath.

~~~sh
w=../../results/three-gluon-reference
mkdir -p "$w"
python3 -B traces.py "$w"
cmp flavors.csv "$w/flavors.csv"
cmp reference.csv "$w/reference.csv"
~~~
