# Virtual gluon on the produced quark pair

[pair.py](pair.py) computes the complex virtual QCD contribution to
$\ell^-\ell^+\to q\bar q$ for all three charged leptons and all six
quarks of [model 1](../../../models/vars1.mdl). The mass inputs and
Yukawa masses agree, widths are zero, $g_s$ is `GG` and
$\mu_{\rm UV}=\mu_{\rm IR}=M_Z=M_W/\sqrt{1-s_W^2}$. The two points
$(\sqrt{s},\cos\theta)$ are $(500,0.4)$ and $(800,-0.27)$, with energies
in GeV. The angle runs from the incident negative lepton to the final
quark, with azimuth zero.

[reference.csv](reference.csv) gives all 16 spin choices at every
point, including the mass-suppressed amplitudes. The labels `h1` through
`h4` are twice the physical helicities in the order shown above. Each row
gives one matching color with the overall $i$ removed. The tree
coefficient $B$ is real. `ir_re,ir_im` give the coefficient of
$1/\epsilon_{\rm IR}-\gamma_E+\log(4\pi)$, and `re,im` give the finite
part of the virtual amplitude $V$. The complex color-summed interference
for a fixed spin choice is $6B^*V$. Sum over spins and divide by four
for the initial-spin average. This check addresses the virtual QCD
contribution alone. An inclusive rate also needs real radiation.

## Independent calculation

We reuse the Feynman-gauge [two-component open-line calculation](../ew-pair-nlo-reference/README.md)
and its [Cartesian spinor products](../ew-weak-vertex-reference/README.md).
There is only one colored line. The two outer insertions therefore have
exactly the spin products of a virtual photon on that line. We replace
their overall $e^2 Q_q^2$ by $C_F g_s^2$ with $C_F=4/3$, retaining the
tree couplings at the central photon, Z, neutral Goldstone and Higgs
insertions. There is no initial gluon attachment or gluon box. Each
internal momentum remains off shell in the two-component product.
The calculation uses no HEPCAT amplitude, generated source or MadLoop
coefficients. It uses the same COLLIER integral library as other
HEPCAT checks.

For $U=C_Fg_s^2/(16\pi^2)$ and $L=4+3\log(M_Z^2/m_q^2)$, write
$B=B_V+B_S$ for the vector and scalar insertions. The real on-shell
external field and Yukawa shifts and the local rational terms add

$$
-U[(\Delta_{\rm UV}+2\Delta_{\rm IR}+L)B+
   (3\Delta_{\rm UV}+L)B_S+2 B_V+4 B_S].
$$

The integral bridge uses binary128 precision and varies the infrared
constants separately. The double pole vanishes. The script checks the
remaining complex simple pole for each amplitude against

$$
2U\left[\frac{\operatorname{acosh}r-i\pi}{\sqrt{1-1/r^2}}-1\right]B,
\qquad r=\frac{s}{2m_q^2}-1.
$$

Across 576 rows the largest UV residue and soft-pole difference were
$5.89\times10^{-18}$ and $2.39\times10^{-16}$ divided by the norm of
the Born spin array at the corresponding point.

## Reproduction

With Python 3, NumPy, GNU Fortran and the repository's quad-precision
COLLIER build, run from the HEPCAT root. Change the MadGraph path if
needed. The first build can be omitted for an existing COLLIER tree.

~~~sh
r=tests/checks/pair-gluon-reference
b=tests/results/pair-gluon-reference
mkdir -p "$b"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$b/quad"
col="$PWD/$b/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$col/modules" "$r/../ew-pair-nlo-reference/tensor.f90" -L"$col" -lcollier -Wl,-rpath,"$col" -o "$b/tensor.so"
python3 -B "$r/pair.py" "$b/tensor.so" "$b/check.csv"
cmp "$b/check.csv" "$r/reference.csv"
~~~

The last digits can change with the numerical libraries or platform.
