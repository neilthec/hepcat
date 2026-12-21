# Elastic charged-lepton scattering at one loop

[elastic_check.py](elastic_check.py) evaluates the complete virtual
electroweak interference in Bhabha scattering for the electron, muon
and tau. The incoming negative lepton travels along $+z$, the outgoing
negative lepton toward positive $x$. The [192 fixed-spin rows](helicity.csv)
use twice the physical helicities in negative, positive order.
The [12 averages](averaged.csv) sum final spins and divide by four
for the initial spins. We tabulate $|B|^2$ and the complex pole and
finite part of $2B^*V$ at $(\sqrt{s},\cos\theta)=(500,0.4),(800,-0.27)$
and $\mu=M_Z,2M_Z$ in GeV.

## Independent calculation

We use the [massive electroweak setup](../charged-pair-full-madloop/)
for MG5_aMC 3.8.1, with its real on-shell subtractions, full model 1
masses, Thomson charge, diagonal flavor mixing and zero widths.
The original export used the private UFO name Portal, equivalent to
FullDecays in the script. A single electron export includes 8 Born
terms, 770(+6) loops and 158 rational terms. The other two processes
follow by permuting complete generations. No HEPCAT amplitudes enter
the generator.

We obtain the [subtractions](subtractions.csv) from the following
two-component tree. In the real scattering plane choose the spin
columns $(c,d)$ and $(-d,c)$, with $(c,d)=(1,0)$ in the initial
state and $(\cos(\theta/2),\sin(\theta/2))$ in the final state.
Use $U=\sqrt{E+p}$ and $V=m/U$, with $E=\sqrt{s}/2$. The left
and right factors are $(V,U)$ for a positive-helicity lepton,
$(U,V)$ for negative, $(U,-V)$ for a positive-helicity antilepton
and $(V,-U)$ for negative. Each pair uses the same axis.

Take $(a,b,x,y)=(v_2,u_1,u_3,v_4)$ in the annihilation term.
For the exchange term take $(u_3,u_1,v_2,v_4)$, replace $s$ by
$t=-2p^2(1-\cos\theta)$ and subtract. Write $(ab)$ for the
ordinary two-component inner product. At chiralities $i,j$ use
$P=(a_i y_j)(x_j b_i)$. The two vector currents contract to
$2[(a_i b_i)(x_j y_j)-P]$ for $i=j$ and $2P$ otherwise.
For scalar exchange define
$S_\pm(a,b)=(a_L b_R)\pm(a_R b_L)$. The Higgs and neutral scalar
terms for invariant $k$ are

$$
 -\frac{m^2 S_+(a,b)S_+(x,y)}{v^2(k-M_h^2)},\qquad
 \frac{m^2 S_-(a,b)S_-(x,y)}{v^2(k-M_Z^2)}.
$$

Vary both contributions with the common real mass and field shifts,
keeping the external spinors fixed. Interfere their difference with
the full tree. This preserves all exchanges, including their signs.

## Controls

The driver checks the independent Born square, every spin sum,
the vanishing double pole, the [massive soft pole](../charged-pair-full-madloop/)
and the finite scale change by $\log(4)$ times the pole.
All errors below are normalized to the averaged Born square. The
scale residual is below $1.67\times10^{-15}$. The differences from
the [independent signed calculation](../elastic-pair-reference/)
are below $7.21\times10^{-15}$ for fixed spins and
$2.58\times10^{-15}$ for averages.

For the primary tables the [scalar integrals](../charged-decay-madloop/)
use the known external mass squares. The [native spins](native-helicity.csv)
and [native averages](native-averaged.csv) use unmodified scalar
inputs. The [pole tests](pole-checks.csv) fail for the native muon
and tau results at 800 GeV at both scales. The maximum native
discrepancies are 4.46 for fixed spins and 2.75 for averages.
These diagnostic points are excluded from matched-input validation.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/elastic-pair.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/elastic-pair-madloop/elastic_check.py" "$MG5" "$UFO"
~~~

Append `--reuse` to scan a compiled project or `--replay` to recompute
the shifts from the 24 raw logs. The local archive is
`tests/results/elastic-pair-mg/elastic-pair-madloop-raw.zip`.
A new generation needs no cache.
