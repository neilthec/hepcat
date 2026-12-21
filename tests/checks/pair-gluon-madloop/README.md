# Virtual gluon correction to charged lepton annihilation

[MadLoop](https://arxiv.org/abs/1103.0621) computes the renormalized
one-loop QCD interference for $\ell^-\ell^+\to q\bar q$. All 18 flavor
pairs use pole masses and equal Yukawa masses from [model 1](../../../models/vars1.mdl).
Set the widths to zero, the quark mixing matrix to the identity and
$g_s=1.117$. The common scale is $M_Z$ or $2M_Z$, with $g_s$ held
fixed. The two choices of $(\sqrt{s},\cos\theta)$ are $(500,0.4)$
and $(800,-0.27)$, with energies in GeV. The negative lepton moves
along $+z$. The quark lies in the $xz$ plane with positive $x$.

The [driver](pairs.py) runs MG5_aMC 3.8.1 with the original
[loop_qcd_qed_sm UFO](../sm-loop-madloop/README.md) in Feynman gauge.

```text
import model loop_qcd_qed_sm-full
generate e- e+ > b b~ QED=2 QCD=0 [virt=QCD]
```

The second export uses the top slot. MadLoop reports 4 Born, 4 loop,
4 rational and 20 UV contributions in each. Both projects include
photon, Z, neutral Goldstone and Higgs exchange. The correction contains
only the virtual gluon on the produced pair. It has no internal flavor
sum. Within each charge family the driver sets the lepton and quark
pole and Yukawa masses to the requested values. The two massive quark
slots retain the model's own massive QCD wave function and Yukawa
counterterms. HEPCAT supplies no matrix elements, counterterms or fitted
constants. The virtual comparison by itself gives no inclusive cross
section.

## Results and normalization

[Fixed spins](helicity.csv) are labeled by twice the four physical
helicities in the order displayed above. Each row gives the color sum
of $|B|^2$ for the Born amplitude and the real and imaginary parts of
$2B^*V$ for the infrared pole and finite remainder. MadLoop includes
all couplings and loop factors. For the imaginary projection a
[separate build](../gluon-quark-vacuum-madloop/vacuum.py) retains
the imaginary interference in both the local terms and CutTools.
These projections cannot resolve a component orthogonal to $B$.
The [averages](averaged.csv) come from separate calls summing all
spins and dividing by four. There are 1,152 fixed rows and 72 averages.

For each build the script checks both CutTools reduction orders
(CTModeRun 4 and 5), successful status 120, all 16 helicities,
the spin sum, the absence of double poles and the complex soft pole.
With $\cosh\chi=s/(2m_q^2)-1$ the latter, divided by the Born square,
is

$$
\frac{C_F g_s^2}{4\pi^2}[(\chi-i\pi)\coth\chi-1],\qquad C_F=4/3 .
$$

Doubling the scale adds the pole coefficient times $\log 4$ to the
finite part. For the matched inputs the largest reduction-order,
soft-pole and scale residuals in units of the averaged Born square
are $1.06\times10^{-16}$, $2.45\times10^{-15}$ and $6.74\times10^{-15}$.

## Reproducing the precision checks

We retain all three evaluations. They use the same input cards, the
same momenta and the same MadLoop amplitudes. No residual was subtracted
from a matrix element.

1. [Native spins](native-helicity.csv) and [averages](native-averaged.csv)
   use the generated model functions and original CutTools. The driver
   sets the OneLOop shell threshold to $10^{-10}$ after initialization.
2. The [shell spins](shell-helicity.csv) and [averages](shell-averaged.csv)
   restore the external squared masses in the multiple-precision scalar
   integral inputs with the [decay replay](../charged-decay-madloop/decays.py).
   Forming $E^2-|\mathbf p|^2$ from binary64 external momenta can lose
   accuracy for light quarks. If an invariant lies within $10^{-9}$
   GeV$^2$ of a model mass squared, the replay uses the corresponding
   squared mass. The windows are disjoint. No finite parts are supplied.
3. The main tables also use a local copy of the generated
   `Source/MODEL/model_functions.f`. In the real-argument branch of
   `MP_REGLOG` at line 564 the generated complex constructor has
   default precision despite both arguments having kind 16. The replay
   changes exactly one line in this copy.

```diff
-          ARG=CMPLX(REAL(ARG,KIND=16),0.0E0_16)
+          ARG=CMPLX(REAL(ARG,KIND=16),0.0E0_16,KIND=16)
```

The [diagnostics](diagnostics.csv) give the maximum absolute difference
for each pair of builds across the spin average and every helicity,
normalized to the averaged Born square. They also test the origin of the
last shift for helicities $(-1,1,-1,1)$. With opposite incoming helicities
the scalar exchanges vanish. The finite on-shell shift from the two
fermion legs is $-C_F g_s^2[4-3\log r]/(16\pi^2)$ in the amplitude,
where $r=m_q^2/\mu^2$. Rounding the logarithm argument to binary32
therefore changes the real interference divided by its own Born square by

$$
\frac{g_s^2}{2\pi^2}\log\left(\frac{\mathrm{binary32}(r)}r\right).
$$

The observed shell-minus-typed difference agrees with this prediction
to $1.43\times10^{-15}$ or better in all 72 cases. Against the separate
[Feynman projections](../pair-gluon-reference/README.md) at $M_Z$, the
maximum difference over 576 spin choices in units of the averaged Born
square is $5.35\times10^{-6}$ or less for the native build,
$8.12\times10^{-9}$ for the shell replay and $4.35\times10^{-14}$ or
less for the final replay.

## Running the driver

Use the prerequisites and UFO described in the
[MadLoop reference](../sm-loop-madloop/README.md), Python with mpmath,
and an empty temporary directory. Set MG5 and UFO to absolute paths to
the respective installations. Only private copies are built.

```sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/pair-gluon.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/pair-gluon-madloop/pairs.py" "$MG5" "$UFO"
```

Add `--reuse` to run the compiled probes again or `--replay` to
regenerate the CSV files and controls from the 432 raw logs. The latter
requires no generated process directories.
