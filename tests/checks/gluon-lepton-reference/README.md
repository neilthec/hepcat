# Gluon fusion to charged-lepton and neutrino pairs

[leptons.py](leptons.py) computes the loop-induced one-loop amplitude
by independent Feynman traces in two-component spinors. We use the
six model-1 quark masses, zero widths and \(\mu=M_Z\). The result
is UV and IR finite. The gluons enter along \(+z,-z\) with linear
polarizations along \(x,y\). A single matching adjoint color is
understood. [reference.csv](reference.csv) gives 288 signed
projections at \((\sqrt s,\cos\theta)=(110,0.3),(250,-0.4),(500,0.27)\).
The angle is that of the outgoing fermion in the positive-\(x\)
half plane. For each spin the Higgs, Z and total amplitudes are
separate complex numbers. No interference with a tree is possible.

## Independent loop calculation

All gluons attach to a closed quark triangle. Color conservation
excludes a single-gluon insertion on either part of a lepton line.
The two orientations cancel the vector current, including photon
exchange. We check this using both chiralities of the spin trace.
The axial spatial components vanish on integration. The third
component is odd under \(x\leftrightarrow y\) on the parameter simplex.

For the two gluon momenta \(p,q\), put \(E=\sqrt{s}/2\).
After the parameter shift the three quark momenta are
\(k-p,k,k+q\) with \(k=xp-yq+\ell\). Each two-spinor link acts by
\[
 (L,R)\mapsto (P L+mR,\ mL+\bar P R).
\]
Here \(P\) is its momentum matrix. The script traces these products
for the scalar and axial insertions. Write
\(D=m^2-sxy-i0,\ S=x+y\). For parallel linear states the gluon Ward
identity removes terms proportional only to the metric. The remaining
scalar numerator per orientation is \(2sm(1-4xy)\). For \(x,y\)
polarizations the axial time numerator and its angular term are
\[
 4iE(2-S)(m^2+sxy),\qquad 2iE(3S-2)\ell^2 .
\]
The \(\ell^2\) term contributes a logarithm. The mass-independent
local ambiguity of an individual axial current cancels between
members of each quark doublet, since \(T^u_3+T^d_3=0\). We retain
the complete doublets.

For one mass define
\[
 H=\int_\triangle\frac{m^2(1-4xy)}D,\quad
 A=\int_\triangle\left[\frac{(2-S)(m^2+sxy)}D
                    +(3S-2)\log(D/m^2)\right].
\]
The integration measure is \(dx\,dy\), \(x,y\ge0,\ x+y\le1\).
The code integrates first over \(y\), then splits \(x\) at the
zeros of \(m^2-sx(1-x)\) with \(\log(-r-i0)=\log r-i\pi\).
Integration by parts with \((x,y)(S-1)\) gives
\(A=2I-1/3\), where \(I=\int_\triangle m^2/D\). This constant is
irrelevant to the doublet sum. We check the two complex integrals
independently against \(I=(2m^2/s)\arcsin^2(\sqrt s/(2m))\) continued
through the upper rim of the timelike cut, and
\(H=(1-4m^2/s)I+2m^2/s\).

## Spin projection

Let \(a=g_s^2/(16\pi^2)\) and \(T_R=1/2\). The couplings and
both orientations of the quark loop give
\[
 J_h(xx)=J_h(yy)=4 T_R a s\sum_q H_q/v,\qquad
 J_Z^0(xy)=-J_Z^0(yx)=8i E T_R a\, M_Z\sum_q T_3^q A_q/v .
\]
For the external spin phases see the [charged-pair reference](../charged-pair-full-reference/).
The scalar product of the final spinors is \(2p h_3\delta_{h_3h_4}\),
where \(p\) is the fermion momentum magnitude. Their left-minus-right
time product is \(2m_f\delta_{h_3h_4}\). Thus
\[
 {\cal M}=\delta_{h_3h_4}
 \left[J_h\frac{2p h_3 m_f}{v(s-M_h^2)}
       +J_Z^0\frac{2m_f T_3^f}{v M_Z}\right].
\]
The longitudinal Z term has no pole at \(s=M_Z^2\). In model 1
the neutrino pairs vanish for every polarization.

Run from this directory with Python 3, SymPy and mpmath.

~~~sh
w=../../results/gluon-lepton-reference
mkdir -p "$w"
python3 -B leptons.py "$w"
cmp reference.csv "$w/reference.csv"
~~~
