# The massive quark color current at zero gluon invariant

A real, nonzero on-shell gluon cannot be emitted between equal timelike
quark momenta. Use the analytically continued three-point amplitude at
$p^2=p'^2=m^2$, $k=p'-p$, $k^2=0$. Keep the infrared pole in the result.
There is no finite static chromomagnetic moment of an isolated quark in
this calculation. The [discussion of the top-quark moment](https://arxiv.org/abs/2009.05195)
also distinguishes this limit from a finite-transfer projection.

For a transverse spinor matrix $a$, write $\bar a=\operatorname{adj}(a)$.
Input columns and output rows are analytic spinors with $p R=mL$ and
$L'p'=mR'$. Define $V(a)=L'aR+R'\bar aL$ and $S=L'L+R'R$. The
Born amplitude is $g_sT^a V(a)$, where the generator has the outgoing
color on its row. The virtual correction is

$$
 g_s T^a\left[
 \delta F_1 V(a)+
 \frac{F_2}{2m}(L'k\bar a L+R'\bar k a R)\right].
$$

This uses $X\bar Y+Y\bar X=2(X\cdot Y)$ and $k\cdot a=0$.
Dividing the magnetic spin product by $2m$ gives
$V(a)-(p\cdot a)S/m$. Replacing $a$ by $k$ kills both structures.

## Which products contribute

For each quark, the planner finds five insertions on a quark and
one on two gluon links. The photon, $Z$ and Higgs projections are
the neutral terms of the [electromagnetic calculation](SM-static-moment.md).
The charged term has the partner quark between the two charged ends.
Only that quark carries color, so the second charged term with the
external insertion on the $W$ does not occur. The full partner mass
and the absorptive cut are retained. The quark and adjoint color
products reduce to $(C_F-C_A/2)T^a$ and $(C_A/2)T^a$ respectively.
The code checks the cubic helicity seeds and the common coupling
against model 1. The tests repeat the color contractions explicitly.

At zero transfer, insertion of the conserved color current on every
colored link differentiates the quark two-point product. The two color
weights sum to $C_F$. In the background-current normalization the
coupling and external current normalization cancel. The spin-averaged
proper charge term is the negative of the unprojected average of the
left and right external residues. Adding the real on-shell shifts
cancels both poles and the real part of $\delta F_1$. Retain the
imaginary part of the top coefficient to display the effect of its
open cut in this prescription. It is a perturbative pole projection
for an unstable external top.

## The two-gluon endpoint

Take $t$ as the weight of the massive link and $0<y<1-t$ as the
weight of one gluon. After combining the denominators the translated
momentum is $r=tp-yk$ and the squared mass in the integral is
$m^2 t^2$. We need the coefficient of $(p\cdot a)S$. In the orbital
part of the gluon spin sum the contracted quark momentum and mass
give $(2-D)V(p-r)+Dm S$. Since $V(p-r)=(1-t)m S$, multiplying by
$2r\cdot a$ gives $2mt[2+(D-2)t]$. The antisymmetric product of
$k$ and $a$ gives $2[4m(1-t)-4m]=-8mt$ after moving $p$ and $p'$
to their external spinors. Thus the scalar projection, including
the length $1-t$ of the $y$ interval, contains the integral

$$
 \left(\frac{\mu^2}{m^2}\right)^\epsilon
 \int_0^1 (1-t)t^{-1-2\epsilon}[-4+2(D-2)t]\,dt,
 \qquad D=4-2\epsilon .
$$

Only the constant coefficient multiplies the endpoint pole.
The two moments give $2(\Delta_{\rm IR}+\log(\mu^2/m^2))+6$ in
the HEPCAT convention $\Delta_{\rm IR}=1/\epsilon_{\rm IR}
-\gamma_E+\log(4\pi)$. Multiply by $C_A/2$ and add the quark
insertion $2(C_F-C_A/2)$. With the common coupling restored,

$$
 F_2^{\rm QCD}(0)=\frac{\alpha_s}{4\pi}
 \left[2C_F+C_A\left(\Delta_{\rm IR}+2+\log\frac{\mu^2}{m^2}\right)\right].
$$

This agrees with the separate color terms in
[Manohar, Eqs. (29) through (34)](https://arxiv.org/pdf/hep-ph/9701294#page=10)
after changing the dimensional parameter from $4-D$ to $(4-D)/2$.
Taking a small spacelike transfer to zero after integration does not
give the same regulated expression for the two-gluon term.

## Run and verify

`sew_static_gluon(sm,"t")` builds the form factors with mass list
$(m_t,m_t,0)$. `static_gluon_spinors(sm,f)` gives the two full spin
expressions. `evaluate_static_gluon(f,sm,in,alpha_s)` returns each
UV and IR coefficient and finite complex part. The model defaults
are used by `evaluate_static_gluon(f,sm)`.

```sh
"$build/hepcat-loop-formulas" models sm staticgluon.t.loop mathematica
"$build/hepcat-loop-formulas" models sm staticgluon.u.F2 latex
dir=tests/results/static-gluon
"$build/hepcat-sm-loop" models static-gluon --spinas "$dir"
cmake -S "$dir" -B "$dir/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$dir/build"
"$dir/build/static_gluon-run" models
ctest --test-dir "$build" -R sm_static_gluon --output-on-failure
```

The export contains 14 pairs of Mathematica and LaTeX files per
flavor. Its linked SPINAS `current::amp` returns Born, UV, IR and
finite coefficients for zero-based color labels. Tests cover both
gluonic dyads, the Ward substitution, every external quark spin and
the color basis. At $\mu=M_Z$ and $2M_Z$ compare the complete
coefficients with the [independent projection](../../tests/checks/static-gluon-reference).
The separate [MadLoop comparison](../../tests/checks/static-gluon-madloop)
takes the spacelike limit only for the electroweak and Abelian
magnetic contributions. It does not test the singular two-gluon term.
