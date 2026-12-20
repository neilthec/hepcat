# Independent weak one-loop reference for charged pair production

These tests evaluate the signed, renormalized weak amplitude for
$e^-e^+\to t\bar t,b\bar b,\mu^-\mu^+$ with conventional Feynman rules
and two-component spinors. The tests use no HEPCAT amplitude, coupling
routine or generated code. The ordinary inputs come from model 1, with
diagonal quark mixing, vanishing widths, the Thomson charge and the
subtraction scale $\mu=M_Z$. An additional set replaces the electron
mass by 35 GeV everywhere, including its Yukawa coupling. This makes
small mass terms easier to resolve.

## What the tables contain

* `reference.csv` contains 288 signed amplitudes in the unitary
  prescription. Each row gives the field, electron mass, energy and
  cosine between the two fermions, then twice the physical helicities
  of the electron, positron, final fermion and final antifermion. The
  azimuth is zero. The Born amplitude is real in this convention.
  `bosonic` contains the bosonic insertions on exchanged lines and the
  shifts of the bosonic parameters. `external` contains the mass and
  residue corrections on the open fermions. `closed` gives the
  separately renormalized fermion-loop terms. `weak` is the sum of
  all three, the vertices on both lines and the boxes. Each amplitude
  is given for one matching color with the overall $i$ removed.
  `uv` is the pole coefficient, `re` and `im` the finite components.
  The largest residual UV pole in the total was $3.89\times10^{-16}$.
* `constants.csv` gives the independent weak counterterms in Feynman
  gauge (F) and unitary gauge (U), excluding closed fermion loops.
  `de`, `ds`, `dc` and `dv` are fractional shifts in $e,s_W,c_W,v$.
  `dw`, `dz` and `dh` are additive shifts in the squared masses
  $w=M_W^2,z=M_Z^2,h=M_h^2$. `dt` is the one-point counterterm $-T$.
  `dm` is the additive fermion mass shift and `dL`, `dR` are full
  field shifts. Each external end carries half its field shift.
* `feynman.csv` and `feynman-helicity.csv` supply the 105 spin averages
  and 80 fixed-helicity subtractions for the
  [MadLoop comparison](../ew-pair-weak-madloop/README.md). The channels
  label the beam by `e` for the model input or `x` for 35 GeV and the
  final species by `t`, `b` or `m`. These files give the Born **square**
  and the projections $2B^*\delta B$ for the real counterterm (pole
  and finite part), a local photon contribution, and the absorptive
  terms explained below. All include the final color sum. Only the
  spin averages include the factor $1/4$ for initial spins.

The open-line QED corrections, QCD and real radiation are separate.
The bosonic on-shell W mass counterterm includes its W and photon loop.
The local photon term in the last two tables is only for separating
the photonic part of a combined rational vertex in the independent
comparison. It is excluded from the signed weak result.

## Assembly of the unitary-gauge check

The [electroweak reference](../ew-reference/README.md) supplies the
bosonic transverse and Higgs insertions and on-shell constants. The
five current products and their shifts follow the
[closed fermion check](../ew-closed-pair-reference/README.md). For
the longitudinal Z insertion the charged vector contribution cancels
against its contact term. Only the Z and Higgs loop and its contact
term survive. Write $s$ for the squared energy, $a=h-z-s$ and
$B=B_0(s;z,h)$. The identity
$2p\cdot k=[(p+k)^2-h]-[k^2-z]+a$ reduces the longitudinal product to

$$
 \Sigma_{ZZ,\parallel}^{\rm bos}(s)
 =\frac{e^2}{16\pi^2s_W^2c_W^2}
 \left[z B-\frac{a^2B+a A_0(z)+(2s-a)A_0(h)}{4s}
       +\frac{A_0(h)}4\right].
$$

The code multiplies the longitudinal Born term by
$\Sigma_{ZZ,\parallel}^{\rm bos}/z-2\delta v/v$. For the open-fermion
shifts it keeps the chiralities on each vector current separate, even
on the temporal Z term. Each scalar current receives
$(\delta Z_L+\delta Z_R)/2+\delta m/m$ from its two ends and mass.
The external momenta and spinors stay fixed under these variations.

The [two-fermion vertices](../ew-weak-vertex-reference/README.md)
include the finite changes from continuing the angular contractions.
The [two-boson vertices](../ew-boson-vertex-reference/README.md)
use the continued result. The [boxes](../ew-weak-lower-reference/README.md)
are recalculated with the same separation of canceled determinants on
each line. The surviving affine factors are on **different** open
lines. There is no additional trace around a single line. For top and
bottom, the script checks all three lower-point pieces and the
[four-denominator result](../ew-weak-box-reference/README.md) against
their saved values before adding the muon channel. The signed calculation
shares COLLIER with HEPCAT for the tensor integrals. MadLoop supplies
an independent reduction for the matched interference.

## Matching the two external-field prescriptions

The two calculations in `shifts.py` use the same scalar integrals and
the [open-fermion conventions](../fermion-madloop/README.md). The
linear gauge includes the scalar partners. The unitary gauge keeps the
momentum product in each massive vector numerator. The script checks
their differences in masses, couplings and tadpole before writing the
constants. The neutral scalar in Feynman gauge receives
$\delta z-\delta t/v$ in its squared mass. Both prescriptions take the
real parts of the pole conditions.

The top can decay to $bW$. Its external two-point function therefore
has an absorptive part, even when the input widths vanish. Comparing
imaginary amplitudes requires tracking the pieces discarded by taking
the real parts. Let $t=m_t^2$, $b=m_b^2$, $u=t-b-w$. Before the real
projection the only difference in imaginary top shifts is

$$
 \operatorname{Im}(\delta Z_{L,F}-\delta Z_{L,U})
 = \frac{e^2}{32\pi^2s_W^2 w}
   \frac{\pi u\sqrt{u^2-4bw}}{t}.
$$

The code checks this relation using the two-body discontinuity and
keeps the full imaginary external corrections in each prescription.
In Feynman gauge the mass shift and both field shifts also act on the
neutral scalar. In unitary gauge the temporal Z product instead carries
the vector field shifts. For the comparison of the two real on-shell
prescriptions, add `absorptive_f` and subtract `absorptive_u` from the
imaginary Feynman-gauge projection. This conversion vanishes for bottom
and muon production and never changes the real interference. The weak
amplitude with an external top is a zero-width calculation.

## Reproduction

Use Python 3 with NumPy, mpmath and SymPy, GNU Fortran and CMake. Set
`MG5` to the MG5_aMC 3.8.1 installation containing
`vendor/collier.tar.gz`. The checked-in vertex and closed-fermion tables
can be regenerated from the linked instructions. The quad build needs
a new directory. Set `work` to a fresh path on a repeat run if it
already contains `quad`. From the repository root run

```sh
ref=tests/checks/ew-pair-weak-reference
work="$PWD/tests/results/pair-weak-ref"
bash csource/qed_nlo/build-collier-quad.sh "$MG5" "$work/quad"
col="$work/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$col/modules" \
    tests/checks/ew-weak-lower-reference/moments.f90 \
    -L"$col" -lcollier -Wl,-rpath,"$col" -o "$work/moments.so"
python3 -B "$ref/shifts.py" "$work/constants.csv"
python3 -B "$ref/amplitudes.py" "$work/feynman.csv"
python3 -B "$ref/weak.py" "$work/moments.so" "$work/reference.csv"
```

The second Python command also writes `feynman-helicity.csv`. The
scalar integrals and field shifts use 55 decimal digits. The tensor
library uses a 113-bit significand. Spinors and their contractions use
binary64. The last digits can depend on platform and compiler.
