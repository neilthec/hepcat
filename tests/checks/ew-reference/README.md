# Independent electroweak two-point reference

This test evaluates the bosonic parts of the ordinary Feynman-gauge
diagrams reduced by [A. Denner, Appendix B, Eqs. (B.1) through (B.5)](https://arxiv.org/pdf/0709.1075#page=108).
It does not call HEPCAT, a tensor reduction library or MadLoop. It
uses the conventional prescription in which the tadpole counterterm
cancels one-point insertions. The explicit one-propagator integrals
in the irreducible two-point functions remain. The reference includes
the finite rational terms of the published reduction.

Use `Sigma_T` for the vector channels and `Sigma_H` for HH. Our AZ
has the opposite sign to Denner's Eq. (B.2) to match the photon sign
in HEPCAT's neutral current. In particular, the mixed fermion term
then carries the product of electric and neutral vector charges.
The on-shell constants use the real part in Eqs. (3.19), (3.32)
and (3.35) with the same sign conversion. The symbols `s` and `c`
in `ds_over_s` and `dc_over_c` denote the sine and cosine of the
weak angle. The charge is defined in the Thomson limit.

The default inputs in GeV are MW = 80.41900244575616, MZ = 91.188,
MH = 125 and mu = MZ. We set alpha = 1/132.507 and all widths to
zero. `oracle.csv` contains the spacelike invariant minus MZ squared,
zero and the pole for each channel. The second AZ point on shell
is at MZ squared. `timelike.csv` has one extra open-cut point per
channel at 400 GeV. In both tables `s` is the invariant in GeV squared.
`uv` and `ir` are coefficients of the separate poles
$1/\epsilon-\gamma_E+\log(4\pi)$, `finite` and `imag` are the real
and imaginary finite parts and the columns prefixed by `d` give
derivatives with respect to the invariant. We use the upper rim,
so a two-mass bubble above threshold has a positive imaginary part.

With positive squared masses $a,b$, the test integrates the logarithm
of $(1-x)a+xb-sx(1-x)-i0$ below threshold. Above threshold it uses
an elementary logarithmic antiderivative on either side of the two
roots. Exactly at a massive pair threshold the slope is singular.
For the special W plus photon threshold, $w=M_W^2$, dimensional
regularization gives

$$
B'_0(w;w,0)=-\frac{1}{w}
\left[1+\frac{\Delta_{\rm IR}+\log(\mu^2/w)}{2}\right].
$$

Here the mass arguments denote squared masses. In the W field
counterterm, replacing $\Delta_{\rm IR}$ by $\log(\lambda^2/\mu^2)$
gives Eq. (B.11) with a photon mass $\lambda$.

## Reproduce the tables

Use Python 3 and mpmath (tested with 1.3.0) from the repository root.
The ordinary C++ regression uses the CSV files directly.

```sh
cd tests/checks/ew-reference
python3 -B check.py
python3 -B reference.py
python3 -B reference.py --timelike 400
python3 -B reference.py --counterterms
```

The first command regenerates both tables in memory and checks their
contents. It also checks finite differences of the slopes, logarithmic
scale dependence, the two-particle discontinuities, the photon-mass
limit and the bosonic ultraviolet coefficients of the electric, weak
and hypercharge couplings for two mass sets. Those coefficients in
units of $\alpha/(4\pi)$ are $-7/2$, $-43/(12s_W^2)$ and
$1/(12c_W^2)$, respectively.

## Independent check of the massive physical polarization prescription

The off-shell functions depend on the choice of fields and gauge.
Use `unitary.csv` and `unitary-timelike.csv` for the prescription with
massive physical polarization numerators and the metric contraction
for the photon. These fixtures have the same points and column order
as the two tables above. They come from independent conventional
unitary-gauge Feynman diagrams, evaluated only in these tests.
The algebra for their numerators and tensor reduction is in
`unitary.py`. The reference shares only the scalar integrals,
input parameters, and on-shell definitions with `reference.py`.

For the vector loop take the transverse component of the usual
three-vector vertex, contract two copies with the two propagator
numerators and average over $d-1$ transverse directions. The test
checks these polynomials against explicit component contractions
in $d=3,4,5,6$ before using symbolic $d$. For $K=k^2$, $L=(k+p)^2$,
$a,b$ the internal squared masses, the coefficient of the bubble
is the numerator at $K=a$, $L=b$. Terms proportional to both
$K-a$ and $L-b$ integrate to scaleless polynomials. Terms proportional
to only one inverse propagator leave a one-propagator integral.
The angular average of $(p\cdot k)^2$ in this last integral is
$p^2k^2/d$. The test keeps the $d$ dependence until taking the UV
residue to recover the finite rational terms. It includes the vector
and scalar seagulls. The printed tables suppress roundoff below
$10^{-45}$ in vanishing sums. The Ward tests use the unrounded values.

Both calculations cancel one-point insertions. With $w=M_W^2$,
$z=M_Z^2$, $h=M_H^2$ and the usual one-propagator integral $A_0$,
the canceled Goldstone tadpoles change the pole counterterms by

$$
R=\frac{\alpha}{4\pi}\frac{2A_0(w)+A_0(z)}{4s_W^2 w},
\qquad
(\delta M^2_{W},\delta M^2_{Z},\delta M^2_{H})_{U}
-(\delta M^2_{W},\delta M^2_{Z},\delta M^2_{H})_{\xi=1}
=-R(w,z,3h/2).
$$

This conversion leaves the weak-angle counterterm unchanged. The
charge agrees after including the photon and mixing terms in each
prescription. Individual field counterterms and generic off-shell
values can differ. The checks cover three mass sets, including
one with open WW and ZZ thresholds at the Higgs pole. For that case
the on-shell counterterms use real parts.

To regenerate this second reference, use mpmath and SymPy (tested
with 1.14.0) in `tests/checks/ew-reference/`.

```sh
python3 -B check_unitary.py
python3 -B unitary.py
python3 -B unitary.py --timelike 400
python3 -B unitary.py --counterterms
```

Run python3 -B fields.py to regenerate fields.csv. Each row gives the
field subtraction in the linear gauge minus that in the unitary gauge at
the MadLoop input masses. Only bosonic diagrams change. These
differences depend on the gauge and are used only in the test executable.
The mass and one-point differences are checked separately by the formula
for R above. No field difference enters the charge or weak angle test.
