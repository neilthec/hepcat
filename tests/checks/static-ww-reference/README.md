# Static electromagnetic moments of the W

[vertex.py](vertex.py) is a direct Feynman calculation for validation.
It uses the [model 1 parameters](../../../models/vars1.mdl), three
complete generations with unit mixing, the Thomson charge, real
on-shell subtractions and zero widths. We sum massive vectors in the
unitary prescription and use the metric for the photon. The charged
fermions, including the light ones, keep their masses. All spinor
traces use two-component matrices. No HEPCAT amplitude, integral
routine or target moment is an input.

## Crossing and normalization

Put $M=M_W$ and use an incoming photon of momentum
$K=(0,k,ik,0)$ and an incoming $W^-$ at rest. We take $k=M/2$.
In the all-outgoing charged-pair order $W^-,W^+$ the momenta are
$q=(M,k,ik,0)$ and $r=(-M,0,0,0)$. Thus $q+r=K$, $K^2=0$ with
$K\ne0$. We use the Cartesian bases $x,y,z$. Let $Y=(0,\mathbf b)$
be the rest polarization of the incoming $W^-$. The analytic dual
of the outgoing one is the rotationless boost

$$
 X=\left(\frac{\mathbf a\cdot\mathbf K}{M},
 \mathbf a+\frac{\mathbf K(\mathbf a\cdot\mathbf K)}{2M^2}\right).
$$

The dot in this boost is Euclidean without complex conjugation.
For the photon take $U=t=(1,0,0,0)$ or $U=z=(0,0,0,1)$ and
check the Ward projection $U=K/M$ separately. The spin letters
in [reference.csv](reference.csv) specify $U,\mathbf a,\mathbf b$ in
this order. Stripping the common $i$, our definition is

$$
 \mathcal M/e = F_1(X\cdot Y)(q-r)\cdot U
 + F_2\big[(X\cdot K)Y\cdot U-(Y\cdot K)X\cdot U\big]
 - F_3\frac{(X\cdot K)(Y\cdot K)}{2M^2}(q-r)\cdot U.
$$

At tree level $(F_1,F_2,F_3)=(1,2,0)$, so $tzz=-2eM$,
$zxz=2ek$ and $zzx=-2ek$. The table gives tree, proper and
counterterm coefficients, residual poles and the sum of the
one-loop contributions in GeV. Its 108 entries include the boson
and fermion sectors and their sum at $\mu=M_Z,2M_Z$.
[moments.csv](moments.csv) gives only the dimensionless one-loop
coefficients. Dividing by the charge form factor to first order gives
the magnetic and electric quadrupole shifts
$\delta F_2-2\delta F_1$ and
$2\delta F_1-\delta F_2+\delta F_3$, respectively, in units of
the corresponding signed charge factors $Q_W e/(2M)$ and
$Q_W e/M^2$. The tree values in these units are 2 and $-1$.
These complex pole projections use an unstable W as an external
state. They are not a decay width or an inclusive observable.

## Evaluation at zero photon invariant

The [charged-pair rules](../ew-ww-outgoing-reference/) give
three boson triangles with a photon, Z or Higgs between the charged
vertices. The neutral bubble has two charged links. The other four
bubbles have a photon or Z with a charged vector at either end.
Each fermion triangle has two identical charged species at the photon
and the actual partner between the W insertions. We take both
orientations with the [chiral traces](../ew-ww-reference/), weighting
the photon by $eQ_f$ and including quark colors. The common ordering
keeps all members of a generation. Neutrinos have zero photon
coupling. The metric pair in the left trace brings the finite
correction from $(2-D)/(-2)=1-\epsilon$.

The zero Gram determinant makes it convenient to do the parameter
integrals directly. The [moment code](parameters.py) measures loop
momenta in units of $M$. For the three shifts $0,q,-r$ use parameters
$1-z,zx,z(1-x)$, with $x,z$ on the unit interval and Jacobian $z$.
Writing the squared masses as $a,b,b$ in units of $M^2$ gives

$$
 D(z)=a(1-z)+bz-z(1-z)-i0,\qquad
 \langle \ell\rangle=z(r-xK)/M.
$$

The bubble has no $x$ integral or Jacobian $z$. Its last quadratic
term is multiplied by the external squared momentum in units of
$M^2$. For $N$ denominators and $j$ metric pairs in the shifted
loop, set $h=j+2-N$. If $h\geq0$ the coefficient per symmetrized
pairing is

$$
 (M^2)^{2-N}\frac{D^h}{2^j h!}
 \left[\Delta_{\rm UV}+\sum_{i=1}^h\frac1i+
               \log\frac{\mu^2/M^2}{D}\right].
$$

For $h=-1$ use $-1/(M^2 D)$. We integrate the powers of $x$
as polynomials. For the logarithms and simple poles in $z$ the
quadratic roots give the real primitives. The negative interval
gives the imaginary logarithm and each interior root contributes
the residue of $1/(D-i0)$. In the soft photon triangle $D=z^2$
and the constant numerator integral is
$[\Delta_{\rm IR}+\log(\mu^2/M^2)]/(2M^2)$.
The poles are defined with $1/\epsilon-\gamma_E+\log(4\pi)$.

In the boson products the trace is linear in dimension for fixed
loop components. We compute that trace in five and six dimensions,
retaining a single radial coordinate for the extra directions.
The $2j$-th power of this spacelike coordinate gives
$(-1)^j(D-4)(D-2)\cdots(D-4+2j-2)$ in the integrated moment.
The first derivative in dimension of both this factor and the
trace contributes when multiplied by a UV pole.

## Pole and charge checks

The counterterm multiplies the tree by
$\delta Z_{WW}+\delta e/e+\delta Z_{AA}/2+
(c_W/s_W)\delta Z_{ZA}/2$. For a fermion loop the mixing
self-energy at zero vanishes and $\delta Z_{AA}=-2\delta e/e$.
The static soft pole cancels between the proper vertex and the
two external charged legs. With real field shifts the real part
of $\delta F_1$ vanishes. The imaginary part survives because the
W has open decay channels. As an independent check we differentiate
the cut of the transverse W two-point integral. For each open
doublet take $X=z(1-z)$ and mass squares $a,b$ in units of $M^2$.
The contribution to $\operatorname{Im}\delta F_1$ is

$$
 \frac{N_c g^2}{16\pi}\frac{d}{ds}
 \int_{sX>a(1-z)+bz}
 \big[2sX-a(1-z)-bz\big]\,dz\bigg|_{s=1}.
$$

Keeping the moving endpoints gives a total of
$0.02607946472853048$. The driver verifies both charge components,
the residual UV and IR poles, the photon Ward identity, independence
of $\mu$, reconstruction of every spin row from three form factors
and a repeat with $k=-3M/4$. The largest residual is below
$1.5\times10^{-15}$ in the stated units.

From the repository root use Python with NumPy, mpmath and SymPy.

~~~sh
r=tests/checks/static-ww-reference
w=tests/results/static-ww-reference
mkdir -p "$w"
python3 -B "$r/vertex.py" "$w"
cmp "$w/reference.csv" "$r/reference.csv"
cmp "$w/moments.csv" "$r/moments.csv"
~~~

Last digits can vary with the numerical libraries.
