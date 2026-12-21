# Gluon fusion into a gluon and a neutral boson

[currents_gg.py](currents_gg.py) calls MadLoop in MG5_aMC 3.8.1 with
the complete massive [model 1](../../../models/vars1.mdl) quark spectrum,
$g_s=1.117$, the Thomson charge, diagonal flavor mixing, zero widths
and $\mu=M_Z$. The [driver](current.f) takes the first incoming gluon
along $+z$ and the outgoing gluon toward positive $x$ at the indicated
angle to $+z$. The points $(\sqrt{s},\cos\theta)$ in GeV are
$(300,0.3),(500,-0.4),(800,0.27)$.

| Final state | Loops | Rational terms | Spin assignments per point |
|---|---:|---:|---:|
| $g\gamma$ | 36 | 6 | 16 |
| $gZ$ | 72 | 24 | 24 |
| $gh$ | 72 | 18 | 8 |

The [MadLoop setup](../gluon-lepton-madloop/fusion.py) uses
quadruple-precision integrands, CutTools mode 4 and the [external
shell replay](../gluon-boson-madloop/matched.py). We keep the full
loop sum and all rational terms. No HEPCAT amplitudes enter the
reference.

## Colors and spins

The [raw flow coefficients](flows.csv) multiply the two traces
$\mathrm{Tr}(T^aT^bT^c)$ and $\mathrm{Tr}(T^aT^cT^b)$, with $a,b$
the incoming gluons in order and $c$ the outgoing gluon. The generator
checks the order and the metric with diagonal $7/3$ and off-diagonal
$-2/3$. Calling these coefficients $X,Y$, the [complex amplitudes](coefficients.csv)
are defined by

$$
 \mathcal M^{abc}=d^{abc}D+f^{abc}F,\qquad
 D=\frac{X+Y}{4},\qquad
 F=\frac{i(X-Y)}4.
$$

For each [fixed spin](helicity.csv) the full color sum is
$(40/3)|D|^2+24|F|^2$. The raw MadLoop square in the flow table
retains its initial color average. We remove that factor in both
physical spin tables. The [averages](averaged.csv) divide the sum
over all spin states by $4\times64$. The labels are twice the
physical helicities. We check the pole and finite contractions
separately and each total against MadLoop's summed call.

The [polarization phases](../gluon-boson-madloop/) are common to the
two flow coefficients. The UFO uses positive vector couplings
relative to the negative Higgs Yukawa. In the Cartesian convention
of the [independent reference](../gluon-current-reference/) this
gives a common minus on $gh$. We keep the original MadLoop phase.
Both color structures contribute to $gZ$. The forbidden $F$ for
$g\gamma$ and $D$ for $gh$ stay below $3.47\times10^{-18}$ and
$1.74\times10^{-18}$ respectively. All absolute trace pole
coefficients are below $1.09\times10^{-17}$.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md) and
absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/gluon-current.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/gluon-current-madloop/currents_gg.py" "$MG5" "$UFO"
~~~

Append `--reuse` to recompile existing exports or `--replay` to read
the nine raw logs and three spin lists. The local archive is
`tests/results/gluon-current-mg/gluon-current-madloop-raw.zip`.
Regeneration works without a cache.
