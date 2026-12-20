# Independent Feynman check of the massive weak boxes

This fixture tests the signed one-loop amplitudes for electron-positron
annihilation to a top or bottom pair. The calculation is in Feynman gauge.
Only the four-link contributions are compared. They do not constitute a
gauge-independent weak correction by themselves.

The program reads the charge, mixing angle and masses from
`models/vars1.mdl`. It uses zero widths, diagonal quark mixing and the
same masses in the spinors and Yukawa couplings. The second sample changes
the electron mass to 35 GeV everywhere, including its coupling and internal
line, to enhance terms that are small for the physical beam.

## Diagram and spin conventions

The tree includes the photon, Z, neutral Goldstone and Higgs. For the
neutral boxes each of the two bosons is independently a Z, neutral
Goldstone or Higgs. There are two orders on the outgoing line for each
of the nine choices. For the charged boxes each boson is a W or charged
Goldstone. Charge flow fixes the order for each of the four choices.
The fermion on the lepton line is a massless neutrino and the one on
the quark line is the other member of the doublet. No photon occurs
inside these loops.

The Feynman rules act on pairs of two-component spinors. With the common
factor $-i$ suppressed, the neutral vector couplings are
$eQ$ for the photon and $e(T_3-Qs_W^2)/(s_W c_W)$ and $-eQs_W/c_W$
for the two Z chiralities. The W has only the left coupling $e/(\sqrt{2}s_W)$.
A scalar acts as $(L,R)\mapsto (bR,aL)$. Write $v=2M_W s_W/e$. The
Higgs has $a=b=m/v$ and the neutral Goldstone has $a=-b=2i T_3 m/v$.
At a charged Goldstone interaction with species $i$ on the conjugate
side and $j$ on the other side, $a=-2 T_{3i}\sqrt{2}m_i/v$ and
$b=2 T_{3i}\sqrt{2}m_j/v$.

The contractions sum the identity and three Pauli matrices with
weights $(1,-1,-1,-1)$ for a vector, and weight $-1$ for a scalar.
The dependence on the internal fermion momentum is linear on each
line. Its coefficients are contracted with the Cartesian moments from
`Dten_cll`, including the metric term. Only finite integrals occur and
the factor $1/(16\pi^2)$ is included.

## Independent routing and normalization

Let $p_1,p_2$ be the incident momenta and $p_3,p_4$ the final momenta
with positive energies. Use the internal lepton momentum $r$ as the loop
variable. The four denominators have momentum shifts
$(0,-p_1,\Delta,p_2)$ with $\Delta=p_3-p_1$ when the boson at the electron
end also touches the outgoing quark, and $\Delta=p_4-p_1$ otherwise.
The internal quark momentum is $r+\Delta$ in the first ordering and
$-(r+\Delta)$ in the second. For every entry we repeat the calculation
centered on the internal quark, using $r'=r+\Delta$ and rotating the
denominators by two positions. The check requires agreement to a relative
tolerance of $10^{-9}$ plus $10^{-16}$ absolute for each complex amplitude.

No HEPCAT code enters this calculation. The integral library is shared
with the native implementation. The separate MadLoop check uses a
different numerical reduction as well as different amplitudes.

`reference.csv` stores 16 helicity assignments for each of 12 mass
and kinematic settings. Energies and masses are in GeV. The cosine is
between the incoming electron and outgoing quark at zero azimuth.
The helicities are doubled and ordered as electron, positron, quark,
antiquark. All amplitudes are for a single matching final color with
the overall $i$ removed. For either box contribution $X$, use
$(3/2)\sum_{\rm spins}\operatorname{Re}(B^* X)$ to obtain the interference
summed over final colors and averaged over initial spins. The Born
square is $(3/4)\sum_{\rm spins}|B|^2$.

## Precision check

The fixture uses binary128 loop integrals. The external kinematics,
spinors and the final contraction of the Cartesian tensors use binary64.
The Fortran bridge reads the integration precision from the COLLIER module.
The script checks that the loaded library uses 113 significand bits internally.

We also repeated the calculation with binary64 loop integrals. The
largest relative change in a complex neutral box amplitude occurred
for $e^-e^+\to b\bar b$ with the model electron mass, $\sqrt{s}=750$
GeV, $\cos\theta=0.79$ and helicities $(+,-,-,+)$.

| Loop integrals | Real part | Imaginary part |
| --- | ---: | ---: |
| binary64 | 0.00014021968361254057 | -0.0001466157079323981 |
| binary128 | 0.00014021968361259 | -0.0001466158797444263 |

The change is $8.47\times10^{-7}$ of the modulus of the complex amplitude.
In the chosen phase convention the Born amplitude is real, so an interference
comparison alone cannot detect the difference in the imaginary part.

## Regeneration

Use NumPy and GNU Fortran. Set `MG5` to the absolute path to MG5_aMC 3.8.1
containing `vendor/collier.tar.gz`. Run from the HEPCAT root with a new
output directory. The build helper promotes the library only. Compile
the validation bridge with the ordinary compiler since its Python interface
uses binary64.

```sh
ref=tests/checks/ew-weak-box-reference
work="$PWD/tests/results/weak-ref"
bash csource/qed_nlo/build-collier-quad.sh "$MG5" "$work"
col="$work/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$col/modules" "$ref/tensor.f90" \
    -L"$col" -lcollier -Wl,-rpath,"$col" -o "$work/tensor.so"
python3 "$ref/reference.py" "$work/tensor.so" "$work/reference.csv"
```

To repeat the binary64 diagnostic, set `col` to a standard double precision
build of COLLIER 1.2.9 containing `modules` and the library. Set `work` to
a separate scratch directory. Repeat the compiler and Python commands
above, adding `--double` to the Python command.

The program uses COLLIER mode 1. It rejects nonzero library error codes,
nonfinite moments and UV poles above $10^{-25}$. It writes the CSV only
after both routings have passed at every point.
