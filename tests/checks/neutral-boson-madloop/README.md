# Neutral loop-induced electroweak amplitudes in MadLoop

The twelve channels below have a vanishing Born amplitude. They are
generated directly as loop-induced processes with MG5_aMC 3.8.1 in
Feynman gauge. For example `generate a z > z z [noborn=QED]`
calls MadLoop with all fermions, W bosons, scalars, ghosts, rational
terms and mixing counterterms required by that process. No HEPCAT
amplitude or fitted coefficient enters the calculation.

| Process | Loops | Rational terms | UV terms | Spins |
|---|---:|---:|---:|---:|
| AAAA | 216 | 10 | 0 | 16 |
| AAAZ | 216 | 10 | 0 | 24 |
| AAAh | 210 | 0 | 0 | 8 |
| AAZZ | 260 | 20 | 0 | 36 |
| AAZh | 288 | 0 | 0 | 12 |
| AAhh | 260 | 20 | 0 | 4 |
| AZZZ | 348 | 40 | 6 | 54 |
| AZZh | 410 | 0 | 0 | 18 |
| AZhh | 416 | 42 | 12 | 6 |
| Ahhh | 342 | 0 | 0 | 2 |
| ZZZh | 666(+12) | 0 | 0 | 27 |
| Zhhh | 648 | 0 | 0 | 3 |

Each label lists the two incoming bosons followed by the two outgoing
bosons. A is the photon. All charged fermions have their
[model 1](../../../models/vars1.mdl) masses in both kinematics and
Yukawa couplings. We use the Thomson charge, zero widths, $\mu=M_Z$
and $(\sqrt{s},\cos\theta)=(300,0.3),(500,-0.4),(800,0.27)$ in GeV.
The first incident particle travels along positive z, and the first
outgoing momentum has a positive x component.

## Conventions and checks

The [630 fixed-spin rows](helicity.csv) use twice the physical
helicities. The [36 averages](averaged.csv) divide the sum of squared
moduli by the number of incoming spin states. Neither includes a final
identical-particle divisor. We retain that factor $1/S$ in the
[last three raw columns](flows.csv), together with native spin labels.
Here $S=2$ for an identical final pair and $S=1$ otherwise. The raw
coefficients are the finite, single and double pole parts of the
complex color-singlet amplitude. The regular square and its poles are
obtained directly from MadLoop. We check them against the coefficients
and independently compare the sum over fixed states with MadLoop's
spin average.

[coefficients.csv](coefficients.csv) gives the same amplitude in the
twice-helicity convention. For comparison with the independent
[background field calculation](../neutral-boson-reference/), the
transverse polarization phases are those of the
[gluon fusion check](../gluon-boson-madloop/README.md). Reversing
the external neutral vector convention gives the amplitude factor
$(-1)^{n_A+n_Z}=(-1)^{n_h}$. All the amplitudes here retain their
MadLoop signs. A change of this phase has no effect on any square.

We use CutTools with quadruple precision integrands and the common
[external shell replay](../charged-decay-madloop/decays.py). Only
$AZ\to ZZ,hh$ have ultraviolet mixing terms. In these two processes
the generated real-input branch of `MP_REGLOG` converts a binary128 real
to complex through default precision. The resulting finite shift comes
from $\log(M_W^2/M_Z^2)$ in the external photon to Z mixing. The
[ordinary records](ordinary-flows.csv) retain this conversion. Our
[second executable](logkind.py) specifies `KIND=16` at that conversion
in a private copy of the generated unit. This leaves the input card,
the generated amplitude, the scalar integrals and the installed software
unchanged.

The largest absolute difference in the signed amplitude from the
independent calculation is $7.08\times10^{-15}$ for ZZZh. The
largest residual pole is $4.86\times10^{-17}$. With the original
logarithm conversion the largest amplitude discrepancy in the two
mixing channels is $1.08\times10^{-11}$. The AAAh and Ahhh null
tests give absolute squares below $6.50\times10^{-37}$. Among the
other channels the largest square difference normalized to the
largest fixed-spin square at that point is $7.72\times10^{-12}$
for Zhhh at 300 GeV.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md) and
absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/neutral-boson.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/neutral-boson-madloop/scattering.py" "$MG5" "$UFO"
~~~

Append `--reuse` to recompile the existing exports or `--replay`
to read the 42 logs and twelve spin lists. The local archive is
`tests/results/neutral-boson-mg/neutral-boson-madloop-raw.zip`.
Regeneration does not depend on this archive.
