# Independent MadLoop test of the fermion subtractions

MG5_aMC 3.8.1 generates the electroweak and QCD virtual corrections to
$t\bar t\to hh$ and, for the massive doublet, $b\bar b\to hh$. A Fortran probe calls SETPARA and reads the common
blocks used by the UV vertices of the generated model. This tests the
counterterms only. The program does not call HEPCAT or evaluate the
complete virtual scattering amplitude.

## Inputs and reproduction

Use the [official loop_qcd_qed_sm model](../sm-loop-madloop/README.md)
and MG installation used for the other SM checks. The SHA-256 of the
original UFO archive is
87ede03c1a9bfe938f5217d57f6e8b4482dd72bae9e999f09413f7f8124aa999.
The script prepares a private copy in an empty directory. From the
repository root, supply absolute paths.

~~~sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results/fermion-madloop
cd "$(mktemp -d tests/results/fermion-madloop/run.XXXXXX)"
python3 "$root/tests/checks/fermion-madloop/generate.py" "$MG5" "$UFO"
~~~

The script writes top.csv and doublet.csv. Add --reuse in the same
directory to read the existing builds again. The masses and scale are in
GeV. All widths vanish, the quark mixing matrix is the identity, and
$\alpha_s=0.118$. The four sets of inputs in top.csv vary the Higgs mass,
scale and weak inputs with only the top massive. The other file adds a
massive bottom quark to the first point and varies its mass over 4.7, 20
and 40 GeV to exercise the unequal-mass functions.

Both files store the unconverted real EW mass and left and right field
counterterms. TMASS_UV stores the imaginary coefficient of the QCD mass
vertex $-i\delta m$. UV_YUK_T stores the relative QCD Yukawa correction
$\delta m/m$. The same convention applies to the bottom. The two QCD
entries check the same mass subtraction with different vertex conventions.

The three pole columns correspond to (epsUV, epsIR) = (0,0), (1,0)
and (1,1) in the generated parameter card. The finite terms must agree
between all three calls. With a massless bottom the first pole vanishes.
The UV and IR coefficients are pole10 and pole11 minus pole10, respectively.
We test them separately along with the finite terms at all four points.

For nonzero bottom mass the generated model contains additional terms
that survive even when both switches vanish. For example, with $m_b=4.7$
the bottom mass term gives $-0.01620305$ GeV in all three columns.
The bottom fields include the massless photon contribution in the
switched part and a mass-dependent correction in the unswitched part.
Interpreting pole11 minus pole10 as the IR coefficient would give
$+\alpha Q_b^2/(4\pi)$ instead of $-2\alpha Q_b^2/(4\pi)$. The difference
moves in the opposite direction in the other pole. We retain the raw
columns and compare only pole11 and the finite terms for the massive
doublet. No UV/IR separation is inferred in this comparison.

With the conversions below, the largest absolute differences are
$3.56\times10^{-15}$ or smaller for the 60 top coefficients and
$1.05\times10^{-12}$ or smaller for the 60 doublet coefficients.
The largest doublet difference occurs in the finite bottom mass
counterterm at $m_b=4.7$ GeV. The test allows an extra absolute
$5\times10^{-12}$ for the three bottom EW parameters. The remaining
comparisons use $5\times10^{-11}\max(|x_{\rm ref}|,10^{-3})$.

## Changing conventions for this test

Only check.hpp makes these changes. The production calculation keeps its
own spin sums and its own one-point prescription. The comparison uses real
on-shell shifts in the zero-width limit. In particular the absorptive part
of the open $bW$ channel is outside the comparison.

Write $m$ for the external mass, $n$ for the internal fermion mass and
$b$ for the squared vector mass. Define the real integrals

$$
 A(a)=a\left(\Delta_{\rm UV}+1+\log\frac{\mu^2}{a}\right),\qquad A(0)=0,
$$

$$
 B(s)=\Delta_{\rm UV}-
 \int_0^1 dx\,\log\left|\frac{(1-x)n^2+xb-sx(1-x)}{\mu^2}\right|.
$$

The test evaluates these functions with elementary real antiderivatives.
Let $L,R$ be the vertex coefficients in units of $e$ and put $g_i=L,R$ for
the respective open ends. To see how the field convention changes, take
$q+k=p$ with $q$ on the fermion link. The coefficient of $p$ in the
integrated $q$ is $Q$, where

$$
 2sQ=(s+n^2-b)B+A(b)-A(n^2).
$$

In the difference between the linear gauge used in MadLoop and the physical
massive spin sum, the extra momentum product is
$k\,\mathrm{adj}(q)\,k=(s-q^2)k-k^2p$. The linear gauge also has a scalar
with the same mass and coefficients $nL-mR,nR-mL$, divided by $\sqrt b$.
After integrating, the differences in the two momentum coefficients and
the mass coefficient, in units of $\alpha/(4\pi b)$, are

$$
 \begin{aligned}
 D_i &=
 g_i^2\big[(s-n^2-b)B-A(n^2)-(s-n^2)Q\big]
 -(n g_i-m g_{\bar i})^2 Q, \\
 D_m &=nLR\big[bB+A(n^2)\big]-n(nL-mR)(nR-mL)B .
 \end{aligned}
$$

Here $\bar i$ is the opposite chirality. Evaluating
$-m(D_L+D_R)/2-D_m$ at $s=m^2$ gives
$[m(L^2+R^2)/2-nLR]A(b)$. Summing $W$ and $Z$ yields the same change of
one-point convention as for the [bosonic masses](../ew-madloop/README.md),
with a single power of $m$. The shift to add to the HEPCAT mass term is

$$
 \delta m_{\rm ML}-\delta m_{\rm HEPCAT}
 =\frac{m\alpha}{32\pi s_W^2 M_W^2}
 \left[2A(M_W^2)+A(M_Z^2)\right].
$$

The difference of the field coefficients is obtained from
$D_i+m^2(D_L'+D_R')+2mD_m'$ at $s=m^2$. The bubble derivatives cancel.
For each massive vector the shift is

$$
 \delta Z_i^{\rm ML}-\delta Z_i^{\rm HEPCAT}
 =\frac{\alpha}{4\pi b}
 \left\{
 g_i^2[(m^2-n^2-b)B-A(n^2)]
 +\frac{n}{m}LR[(m^2-n^2+b)B-A(b)+A(n^2)]
 \right\}.
$$

The $W$ has $L=1/(\sqrt2 s_W),R=0$. For the $Z$,
$L=(T_3-Q_f s_W^2)/(s_W c_W)$ and
$R=-Q_f s_W/c_W$, with $Q_f$ the charge of the external fermion.
These differences are IR finite. No field conversion is applied to
the photon, gluon or Higgs terms.

## Independent full virtual amplitude for Higgs scattering

The separate hhhh.py probe evaluates the complete electroweak virtual
amplitude for $hh\to hh$. Its inputs are $m_h=95$, $m_t=173$,
$M_W=80.419$, $M_Z=\mu_R=91.188$ in GeV, $\alpha^{-1}=132.507$,
zero widths and all other fermion masses zero. The value of $m_h$ gives
stable external particles at this order. Reuse the paths above in a
fresh working directory.

~~~sh
cd "$root"
cd "$(mktemp -d tests/results/fermion-madloop/run.XXXXXX)"
python3 "$root/tests/checks/fermion-madloop/hhhh.py" "$MG5" "$UFO"
~~~

MadLoop generates four Born contributions, 582(+21) loops, 20 rational
terms and 20 UV contributions for `generate h h > h h [virt=QED]`.
The scalar state has one color and one helicity configuration. Each
row of the color projection has four identical coefficients. Thus the
loop reduction in polynomial.f includes a common factor $B^*$, where
$B$ is the sum of the four signed Born terms. The script checks this
projection and reads each of the 63 complex CutTools groups immediately
before CT_interface.f takes its real part. The probe divides their sum
by $B^*$ and adds the 40 unprojected rational and UV terms with their unit
color weights. This preserves the absorptive part. It requires $B\ne0$.
The internal MadLoop calculation proceeds unchanged. Its native
$|B|^2/2!$ and $2\,\mathrm{Re}(B^*V)/2!$ give separate normalization checks.

The hhhh.csv entries are dimensionless signed amplitudes $B$ and $V$,
with the full loop normalization included. We use $t=-(s-4m_h^2)
(1-\cos\theta)/2$, $u=4m_h^2-s-t$, $v=2 M_W s_W/e$ and check

$$
 B=-\frac{3m_h^2}{v^2}
 \left(1+\frac{3m_h^2}{s-m_h^2}
 +\frac{3m_h^2}{t-m_h^2}+\frac{3m_h^2}{u-m_h^2}\right).
$$

We use the standard double precision model and integrand, with CutTools
reduction in quadruple precision. In fixed precision mode MadLoop does
not assign an automatic stability verdict. We repeat the calculation
with the outgoing legs exchanged, with $\mu_R=173$ GeV, and with double
precision reduction. The largest absolute changes in the complex
amplitude are $5.73\times10^{-17}$, $2.50\times10^{-16}$, and
$2.33\times10^{-12}$ respectively. A separate trial with the entire
generated model also evaluated in quadruple precision changed the
finite rational and counterterm sum and left a scale dependence of
$2.03\times10^{-8}$. We therefore explicitly set
`UseQPIntegrandForCutTools` to false.
