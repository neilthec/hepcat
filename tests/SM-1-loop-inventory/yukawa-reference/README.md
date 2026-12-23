# Checking the finite Yukawa counterterm with MadLoop

[MadLoop data](madloop.csv) give the virtual QCD correction for
$hh$ and $\gamma h$ scattering to each massive quark pair of
[model 1](../../../models/vars1.mdl). The incident spins are averaged.
Final spins and colors are summed. For each of the three points per
channel we use the same kinematics with three Yukawa couplings. We
multiply the reference Yukawa mass by 1, 0.7, or the
[CRunDec mass at 500 GeV](../yukawa-inputs/crundec.tsv) divided by the
model mass. The propagators and external momenta keep the model
masses. The ratio 0.7 tests a coupling variation without changing any
kinematics.

## Two distinct MadLoop exports

The first export uses the unmodified MG5_aMC 3.8.1 `loop_sm` model.
We use the massive top or bottom slot for quarks of the same electric
charge. These processes at order QCD have no virtual flavor change.
Widths vanish and $\mu_R=M_Z$. In the second export we copy the model
into a private directory and change only the **finite part** of its
Yukawa counterterms at $\mu_y=500$ GeV. The pole, fermion mass and
field counterterms are unchanged. With the common factor
$C_F g_s^2/(16\pi^2)$ removed, the two finite coefficients are

$$
  -4-3\log(\mu_R^2/m_q^2), \qquad 3\log(\mu_y^2/\mu_R^2).
$$

The latter vanishes for $\mu_y=\mu_R$. MadLoop generates the
counterterm insertions independently in each export. Neither export
receives a HEPCAT amplitude or Born derivative. Both use the existing
[external mass restoration](../../checks/charged-decay-madloop/decays.py)
for scalar integrals in quadruple precision. As in the
[gluon checks](../../checks/pair-gluon-madloop/pairs.py), we also
preserve the argument precision in the generated Fortran
`MP_REGLOG` by setting `KIND=16` in its `CMPLX` call. This applies
equally to both exports and leaves the MadGraph installation
unchanged.

The columns `os_re` and `ms_re` give the finite parts of
$2\operatorname{Re}(B^* V)$, including the couplings, at **the same**
Yukawa ratio $r$ but with the two different counterterms.
`born` is the Born square. `ir_re` and `double_re` are the coefficients
of the single and double poles of the interference. The code checks
that both exports agree on the Born and poles before combining their
results. At $r=1$ we also compare to the earlier
[on-shell MadLoop scan](../../checks/neutral-charged-madloop/qcd-averaged.csv)
which used separate analytic subtractions.

As an independent check we divide the Born square by $r^2$ and
interpolate the resulting quadratic at the three ratios. For $hh$
this retains the interference of the terms with one and two Yukawa
vertices. For $\gamma h$ the quotient is constant. We differentiate
the interpolant to check

$$
  \text{ms\_re}-\text{os\_re}
  = \frac{g_s^2}{4\pi^2}
    \left(\frac43+\log\frac{\mu_y^2}{m_q^2}\right)
    r\frac{d}{dr}\,|B(r)|^2 .
$$

Across 108 paired points the maximum difference in the last equation
divided by the Born square is $9.67 \times 10^{-13}$ or less. At
$r=1$ the largest discrepancy in the finite term compared to the
previous on-shell calculation is below $1.39 \times 10^{-13}$ in
the same units. Without the argument precision correction these
bounds were $3.60 \times 10^{-9}$ and $6.15 \times 10^{-9}$.

This test addresses the QCD renormalization of the Yukawa vertices.
The modified UFO is a validation model for these channels only.
Real radiation, electroweak loops and integrated cross sections need
their own checks.

## Reproduce

From the repository root with Python 3.10 or newer run

```sh
ref="$PWD/tests/SM-1-loop-inventory/yukawa-reference"
python3 -B "$ref/check.py"
```

To regenerate the data, set MG to an absolute path to MG5_aMC 3.8.1
and UFO to its `loop_qcd_qed_sm` model. The shared environment setup
copies this second UFO but the probe imports only `loop_sm` and its
private variant. Each scratch directory must start empty. Use a shell
with GNU Fortran and make available.

```sh
set -e
mkdir -p tests/results
scratch=$(mktemp -d "$PWD/tests/results/yukawa.XXXXXX")
for channel in hhb hht Ahb Aht
do
    for scheme in os ms
    do
        work="$scratch/$channel-$scheme"
        mkdir "$work"
        (cd "$work" && python3 -B "$ref/madloop.py" "$channel" "$scheme" \
             --mg "$MG" --ufo "$UFO")
    done
done
python3 -B "$ref/check.py" --collect "$scratch" > "$scratch/madloop.csv"
```
