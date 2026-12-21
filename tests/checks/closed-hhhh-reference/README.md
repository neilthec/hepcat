# Independent one-loop Feynman check of four-Higgs scattering

[hhhh.py](hhhh.py) computes the signed virtual correction to \(hh\to hh\)
using two-component fermion traces, unitary gauge for the massive vectors
and real on-shell shifts. [scalar.f90](scalar.f90) supplies the scalar
triangle and box integrals from binary128 COLLIER. The calculation shares
this integral library with HEPCAT. Its numerators, reductions and
counterterms use no HEPCAT or MadLoop amplitudes. Model 1 supplies the
masses and couplings, with zero widths and the Thomson charge.

The [12 rows](hhhh.csv) use the same kinematics and column order as
[MadLoop](../closed-hhhh-madloop/hhhh.csv). The comparison is made
at 300, 500 and 800 GeV with both signs of the scattering cosine and
with \(\mu=M_Z,2M_Z\). `born`, `re` and `im` are signed amplitude
coefficients after removing the common \(i\). No flux or identical-state
factor is included. The columns `bare_` and `ct_` retain the unrenormalized
and local parts. Their poles multiply
\(1/\epsilon-\gamma_E+\log(4\pi)\). Compare the sum with MadLoop since
the separation depends on the gauge used in each reference. The largest
absolute discrepancy in the real or imaginary parts of the total is
below \(7.3\times10^{-16}\) on this grid.

## Combining the terms

Set \(H=M_h^2\), \(g_3=-3H/v\), \(g_4=-3H/v^2\) and \(d_x=x-H\).
With \(V_4\) the proper four-point function, \(V_3(x)\) the proper
three-point function at invariants \(H,H,x\), and \(\Sigma_h\) the
two-point function with the one-point term canceled, we use
\[
 B=g_4-g_3^2\sum_{x=s,t,u}\frac{1}{d_x},\qquad
 V=V_4+\sum_{x=s,t,u}
 \left[-\frac{2g_3 V_3(x)}{d_x}
       +\frac{g_3^2\Sigma_h(x)}{d_x^2}\right].
\]
The counterterm is the same combination with the replacements
\[
\begin{aligned}
 V_4&\to g_4\left[\frac{\delta H+\delta t/v}{H}
                    -2\frac{\delta v}{v}+2\delta Z_h\right],\\
 V_3&\to g_3\left[\frac{\delta H+\delta t/v}{H}
                    -\frac{\delta v}{v}+\tfrac32\delta Z_h\right],\\
 \Sigma_h(x)&\to -\delta H+d_x\delta Z_h .
\end{aligned}
\]
Here \(\delta t\) denotes the tadpole shift. The [pole shifts](../charged-decay-reference/)
and [three-Higgs subtraction](../closed-hhh-reference/) use the same
real prescription. All internal species are included. The vector
multiplicities are two for W and one for Z. The three independent
boxes have diagonal pairs \((s,t),(s,u),(t,u)\). Fermion loops also
include the reversed order. For each of the three pair invariants
there are two placements of the quartic interaction in a triangle and
one bubble with symmetry factor \(1/2\).

## Reducing the closed products

Take all internal squared masses equal to \(a\) in a given cycle.
With \(D_i=p_i^2-a\) and \(s_{ij}=(p_i-p_j)^2\), replace every
\(r_{ij}=p_i\cdot p_j\) by \((D_i+D_j+2a-s_{ij})/2\). Summing
the two chiral spinor traces in a fermion box yields
\[
 4\left[a^2+a\sum_{i<j}r_{ij}
 +r_{12}r_{34}-r_{13}r_{24}+r_{14}r_{23}\right].
\]
For vectors each subset of momentum projections contributes the
cyclic product of its \(r_{ij}\) times \((-1/a)^k\) for a subset
of size \(k\). The empty subset gives \(D=4-2\epsilon\). Only the
bubble has a pole multiplying this last term. The script also compares
the original spin products with the inverse-denominator polynomial
at a fixed loop momentum.

Cancel the powers of \(D_i\) against their denominators before
integration. At most one extra factor remains over three denominators.
Its linear momentum term is projected onto the two independent
triangle shifts. At most two such factors remain over two denominators.
For the equal-mass bubble with external squared momentum \(s\), write
\(A=A_0(a)\) and \(B=B_0(s,a,a)\). The rank-two coefficients are
\[
 B_{00}=\frac{A/2+(a-s/4)B}{D-1},\qquad
 B_{11}=\frac{A/2+sB/4-B_{00}}s .
\]
The finite term from expanding \(1/(D-1)\) multiplies the UV
residue and is retained. We evaluate \(A,B\) analytically on the
causal sheet and repeat each scalar triangle and box under a cyclic
reordering. The script checks pole cancellation, reality of the local
term, scale independence and \(t\leftrightarrow u\) symmetry.

## Replay

Run from the repository root using Python 3 with NumPy, SymPy and
mpmath, GNU Fortran and CMake. Choose a fresh directory for the
binary128 COLLIER build.

```sh
r=tests/checks/closed-hhhh-reference
w=tests/results/closed-hhhh-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -I"$c/modules" "$r/scalar.f90" -L"$c" -lcollier \
  -Wl,-rpath,"$c" -o "$w/scalar"
python3 -B "$r/hhhh.py" "$w/scalar" "$w/hhhh.csv"
cmp "$w/hhhh.csv" "$r/hhhh.csv"
```

The last command checks exact replay on the same platform. Rounding
near zero may differ on other systems.

For the near-forward and near-backward comparison, reuse the scalar
executable above. The same pole, ordering and scale checks are applied.

~~~sh
python3 -B "$r/hhhh.py" --forward "$w/scalar" "$w/forward.csv"
cmp "$w/forward.csv" "$r/forward.csv"
~~~

These nonzero transfers keep both independent cyclic evaluations within
the original binary128 agreement bound. The exact zero-transfer limit
is tested separately in the native evaluator and generated project.
