# Weak products with canceled fermion denominators

This is a Feynman diagram check of the two weak exchanges in
$e^-e^+\to t\bar t,b\bar b$. It uses the unitary-gauge rules and two-component
spinors. No HEPCAT library or generated expression enters the reference.
The integral library is shared. The quantities below still have UV poles.
Only a complete renormalized prediction can be compared to a physical rate.

## How the terms are separated

Take $p_1,p_2$ incoming, $p_3,p_4$ outgoing and $P=p_1+p_2$. The two
exchanged bosons carry $k$ and $P-k$ from the lepton line to the quark line.
The internal lepton momentum is $r=p_1-k$. The internal quark momentum is
$l=p_3-k$ or $l=k-p_4$, according to which outgoing leg meets the first
boson. The neutral calculation sums both orders of every pair from $Z,h$.
Charge fixes a single order for $W^+W^-$. Use zero widths and diagonal quark
mixing, as in [the four-denominator check](../ew-weak-box-reference/).

The reference uses the spinors and elementary interactions from that check.
Here each weak vector has Cartesian weights $(1,-1,-1,-1)$ and one extra
term with **both** vertices contracted against its full momentum $q$ and
weight $-1/M^2$. At a longitudinal vertex, apply the part of $q$ equal
to the external momentum to its external spinor first. This exchanges
$L$ and $R$ with a factor of $+m$ for a fermion or $-m$ for an antifermion.
The code also checks the unreduced multiplication. The mass form avoids
subtracting nearly equal numbers in terms of order $m_e^2$. There are no Goldstone exchanges in this calculation. A
physical Higgs has weight $-1$. The fermion numerator acts on a pair of
two-spinors as
$$
  (L,R)\longmapsto
  \left[(f^0-\mathbf f\cdot\boldsymbol\sigma)L+mR,\,
        (f^0+\mathbf f\cdot\boldsymbol\sigma)R+mL\right].
$$

Multiply the two vertices and the fermion numerator on each line. In its
own momentum $f=r$ or $l$ this gives a cubic polynomial at most. Divide it as
$$
 N(f)=H(f)+(f^2-m^2)Q(f).
$$
Both $Q$ and $H$ are affine. For example the coefficient of $(f^0)^2$ gives
the constant of $Q$, and minus the coefficient of $(f^1)^3$ gives the
coefficient of $f^1$ in $Q$. Recover $H$ from the constant and linear
coefficients of $N+m^2Q$. The script verifies every monomial in the original
polynomial, including mixed powers. The division uses no HEPCAT endpoint identities.

Cancel $f^2-m^2$ against the complete dimensionally regulated denominator
before projecting the remaining linear momenta onto external space. With
$d_i=r^2-m_i^2$, $d_f=l^2-m_f^2$ and the two weak denominators understood,
the four terms are
$$
 \frac{H_iH_f}{d_i d_f}
 +\frac{Q_i H_f}{d_f}
 +\frac{H_i Q_f}{d_i}
 + Q_i Q_f.
$$
The first term is compared against the separate Feynman-gauge box fixture.
The other three are saved as **upper**, **lower** and **both**, referring
to the canceled fermion denominators. This separation and its continuation
in the regulator must be common to the two calculations.

## Checks and normalization

The Cartesian tensors from COLLIER include their metric terms. We check
the complete UV tensors and their finite external-space traces. For example,
with squared masses $a,b$ on the first and second lines of a bubble and
squared momentum $s$, its metric coefficient has UV residue
$c=(a+b)/4-s/12$. Its four-dimensional finite trace is
$A_0(b)+a B_0+2c$. For a triangle the corresponding trace is the bubble
left after removing its first denominator, plus $a C_0+1/2$. The $2c$
and $1/2$ follow from contracting the UV parts in $4-2\epsilon$ dimensions.
Each entry is also recalculated with the second boson's momentum as the
integration variable. Both routing and four-denominator checks require
agreement to $10^{-11}$ relative plus $10^{-17}$ absolute.

The CSV holds 384 signed helicity amplitudes per component. Each includes
$1/(16\pi^2)$ for one matching final color with the overall $i$ removed.
The three numbers in each group are the real UV residue, real finite part
and imaginary finite part at $\mu=M_Z$. The UV residue is real in the
zero-azimuth plane used here. The electron, positron, quark and antiquark
helicities are doubled. Masses and energies are in GeV. The first sample uses the
masses in model 1. A second sample changes the electron mass to 35 GeV
in all places, including its Yukawa coupling, to expose suppressed terms.

## Regeneration

From the HEPCAT root use Python with NumPy and GNU Fortran. Set `MG5` to
the absolute path to MG5_aMC 3.8.1 containing `vendor/collier.tar.gz`.
The loop integrals use binary128 and the remaining calculation uses binary64.

```sh
ref=tests/checks/ew-weak-lower-reference
work="$PWD/tests/results/weak-lower-ref"
bash csource/qed_nlo/build-collier-quad.sh "$MG5" "$work"
col="$work/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$col/modules" "$ref/moments.f90" \
    -L"$col" -lcollier -Wl,-rpath,"$col" -o "$work/moments.so"
python3 "$ref/lower.py" "$work/moments.so" "$work/reference.csv"
```
