# Closed fermion check for $e^-e^+\to t\bar t$

Run `python3 -B tests/checks/ew-closed-pair-reference/reference.py` from the
repository root with Python 3 and mpmath (tested with 1.3.0). This rewrites
`reference.csv` with 36 significant digits using 50-digit working precision.
The calculation uses the fermion parts of the conventional electroweak
one-loop diagrams. It imports no HEPCAT code and does not run MadLoop.
It checks this subset of the virtual amplitude, with no bosonic loops,
open fermion line corrections, real radiation or QCD.

## Inputs and table

The model1 rows use the numerical inputs in models/vars1.mdl. The heavy
rows replace the electron mass by 35 GeV everywhere, including the electron
and electron-neutrino contribution to the W mass shift. This makes the two
mass-suppressed structures easier to test. Each case uses three full
generations with massless neutrinos, unit CKM matrix, zero widths and
$\mu=M_Z=M_W/c_W$. The electric charge is the Thomson input and
$v=2M_Ws_W/e$. All masses and the center of mass energy are in GeV.

The first two columns select the inputs and $\sqrt{s}$. The following
five real and imaginary pairs are amplitude coefficients, before taking
the interference. The columns de, ds, dc and dv are the fractional
shifts in $e,s_W,c_W,v$. The columns dw, dz, dh are the absolute shifts
in $w=M_W^2,z=M_Z^2,h=M_h^2$ in GeV squared. The last column gives
the counterterm $\delta t=-T$ in GeV cubed. The shifts are real finite
parts in the convention that subtracts
$1/\epsilon-\gamma_E+\log(4\pi)$. The complete five coefficients are
ultraviolet finite.

## Independent reduction

For the transverse and Higgs insertions use the fermion terms in
[A. Denner, Appendix B, Eqs. (B.1) to (B.5)](https://arxiv.org/pdf/0709.1075#page=108)
and the on-shell conditions in Section 3. The sign of the mixed insertion
is converted to the HEPCAT photon convention. The neutral Goldstone
check uses the two-point identities of
[A. Denner, G. Weiglein and S. Dittmaier, Eqs. (25) to (30)](https://arxiv.org/pdf/hep-ph/9410338#page=10)
restricted to fermion loops.

For each flavor put $a=m_f^2$, $K=N_c a/(16\pi^2v^2)$,
$A=a(1+\log(\mu^2/a))$ and $B_s=B_0(s;a,a)$ with its pole removed.
The logarithm carries the upper-rim prescription, so that
$\operatorname{Im}B_s=+\pi\sqrt{1-4a/s}$ above threshold. For one unit
of vector charge the transverse insertion reduces to

$$
V_s=\frac{N_c e^2}{12\pi^2}
\left[(s+2a)B_s-2a\log(\mu^2/a)-s/3\right].
$$

The terms proportional to $a\log a$ vanish for a massless neutrino.
With $g_V=(I_3/2-Qs_W^2)/(s_W c_W)$ and $g_A=I_3/(2s_W c_W)$, sum
$Q^2 V_s$, $Qg_V V_s$ and $(g_V^2+g_A^2)V_s-2KzB_s$ for AA, AZ and ZZ.
The W mass shift follows by integrating the charged pair directly.
For squared masses $a,b$ put $u=(1-x)a+xb$ and $t=wx(1-x)$. The
contribution is

$$
\delta w=\frac{N_c e^2}{16\pi^2s_W^2}
\int_0^1 dx\,(2t-u)\log\frac{\mu^2}{|u-t|}.
$$

The two scalar ends close with the same sign for the Higgs and opposite
signs for the neutral Goldstone in the equal-chirality mass terms.
With the two-component contraction $(P,Q)=\tfrac12\mathrm{tr}(P\,\mathrm{adj}\,Q)$,
the two closures reduce to
$\Sigma_H=-2K[2A+(4a-s)B_s]$ and $\Sigma_{\chi\chi}=-2K[2A-sB_s]$.
The one-point contribution is $T/v=-4KA$. Eliminating the mixed
$Z\chi$ insertion gives the independent longitudinal check

$$
\frac{\Sigma_{ZZ,\parallel}}{z}
=-\frac{\Sigma_{\chi\chi}-T/v}{s}
=-2K B_s.
$$

No additional tadpole attachment survives. The diagonal real Yukawa
coupling gives no Higgs-vector mixing. The vector part is odd under
interchanging the two links and the axial part vanishes.

## Coefficient definitions

Use $\delta z=\operatorname{Re}\Sigma_{ZZ,T}(z)$ and
$\delta h=\operatorname{Re}\Sigma_H(h)$. The four fractional shifts obey
$d_e=\Sigma'_{AA,T}(0)/2$, $d_c=(\delta w/w-\delta z/z)/2$,
$d_s=-(c_W/s_W)^2 d_c$ and $d_v=\delta w/(2w)+d_s-d_e$.
The table gives the following coefficients in order.

$$
\begin{aligned}
R_\gamma &=2d_e-\Sigma_{AA,T}(s)/s,\\
R_{\gamma Z} &=-\Sigma_{AZ,T}(s)/s-2s_Wd_s/c_W,\\
R_Z &=2(d_e-d_s-d_c)-[\Sigma_{ZZ,T}(s)-\delta z]/(s-z),\\
R_D &=\Sigma_{ZZ,\parallel}(s)/z-2d_v,\\
R_S &=-[\Sigma_H(s)-\delta h]/(s-h)-2d_v.
\end{aligned}
$$

The first and third multiply the transverse photon and Z Born amplitudes.
The second multiplies both transverse mixed products, each with denominator
$s-z$ and one electric and one weak current. The last two multiply the
regular axial divergence and Higgs Born terms. An independent check on
the signs at a right scattering angle uses equal helicities within each
pair. For positive incoming helicities and either both positive or both
negative outgoing helicities, the transverse products vanish. With
$\beta_f=\sqrt{1-4m_f^2/s}$ the two corrections in the HEPCAT phase
convention are

$$
\frac{m_e m_t}{v^2}\left[R_D\mp\frac{s\,\beta_e\beta_t}{s-h}R_S\right].
$$
