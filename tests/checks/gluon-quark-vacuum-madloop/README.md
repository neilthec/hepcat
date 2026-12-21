# Massive quark contribution to gluon vacuum polarization

A free on-shell gluon has $q^2=0$. To test both signs of $q^2$,
we insert the quark loop in the gluon exchanged between two distinct
quark currents. MadGraph5_aMC 3.8.1 generates one Born diagram,
one quark loop and one local $R_2$ vertex for each process. The
[generator](vacuum.py) reads the model 1 inputs and no HEPCAT result.

| Channel | Reaction | $q^2$ | Masses in the loop |
| --- | --- | --- | --- |
| `annihilation` | $u\bar u\to d\bar d$ | $s$ | $u,d,s,c,b,t$ in the bottom slot |
| `scattering` | $ud\to ud$ | $t$ | $u,d,s,c,b,t$ in the bottom slot |
| `top` | $u\bar u\to d\bar d$ | $s$ | $t$ in the top slot |

We select `QED=0 [virt=QCD]`, two gluon attachments and two internal
lines of the chosen flavor. For this contribution the quark is a
color triplet with a vector coupling. The only flavor dependence is
its mass. The `loop_qcd_qed_sm` UFO provides massive $R_2$ terms for
the bottom and top slots only. Changing the bottom pole and Yukawa
masses together therefore tests each massive quark with its full
rational term. The final eight rows check the top mass again with
the original top slot. The driver verifies the mass-dependent
rational coupling in each export.

## Inputs and normalization

Use zero widths and the masses in `models/vars1.mdl` throughout.
The external masses are $m_u=0.00216$ and $m_d=0.00470$ GeV. The
remaining loop masses in GeV are $m_s=0.095$, $m_c=1.3$, $m_b=4.2$
and $m_t=172.5$. The elementary gluon coupling `GG` is 1.117, so
$\alpha_s=\mathrm{GG}^2/(4\pi)=0.0992879358956919$. This identifies
the coupling at both ends of the cut independently of any running
coupling default. The scale is $\mu=M_W/\sqrt{1-s_W^2}$.
The fixed grid uses $\sqrt{s}=2,25,300,500$ GeV and the cosine
of the angle between legs 1 and 3 is $-0.64$ or $0.30$.
The low-energy points are checks of the massive bubble function.

The [104 rows](vacuum.csv) report the Born square and coefficients of
$2B^*V$, summed over final spins and colors and averaged over 36
incoming states. `double_pole`, `single_pole` and `finite` are real.
`imaginary` and `imag_single_pole` are imaginary projections of the
finite part and simple pole. The second executable takes the imaginary
part after reduction and in the local rational sum. No field or
parameter counterterms are included. The comparison is for the bare
transverse quark insertion. Gluon and ghost loops, longitudinal
operators, the field subtraction at $q^2=0$ and the full four-quark
correction are outside this test.

The [native test](../sm-gluon-quark-vacuum.cpp) reads the elementary
model masses and couplings and reconstructs the momentum transfer.
With the sign convention in [sm_vacuum.hpp](../../../csource/sm_vacuum.hpp),

$$
\frac{2B^*V}{|B|^2}=-2\Pi_q(q^2).
$$

The factor $T_R=1/2$ is already in `fermion_vacuum(...).gluon`.
The largest absolute residuals after division by the Born square
were $2.26\times10^{-17}$ in the poles and $5.39\times10^{-14}$
in the complex finite part.

## Reproduction

Use [MadGraph and the electroweak UFO](../sm-loop-madloop/README.md).
From the repository root, supply absolute paths without spaces.

```sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/gluon-quark-vacuum-madloop"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/quark-bubble.XXXXXX")
cd "$work"
python3 "$ref/vacuum.py" "$MG5" "$UFO"
```

Use `--reuse` to rebuild the probes and `--replay` to repeat the
checks from saved raw outputs. The driver requires status 120,
quadruple-precision CutTools integrands and reduction, no double
pole and no cut below threshold. It checks the reversed reduction
order and the shift of the finite coefficient by $\log(4)$ times
the simple pole when doubling the scale at fixed coupling.
The largest normalized control residual was below $7.70\times10^{-14}$.
