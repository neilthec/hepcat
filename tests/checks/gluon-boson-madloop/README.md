# Loop-induced gluon fusion into electroweak bosons

[bosons.py](bosons.py) generates the complete MadLoop virtual
correction for each pair below. The initial gluons travel along
$+z,-z$. The first listed daughter has positive $x$, and its
cosine is measured relative to $+z$. The [driver](pair.f) uses
$(\sqrt{s},\cos\theta)=(300,0.3),(500,-0.4),(800,0.27)$ with
energies in GeV and both daughters at their physical masses.

| Pair | Loops | Rational terms | Helicity choices per point |
|---|---:|---:|---:|
| $\gamma\gamma$ | 36 | 6 | 16 |
| $\gamma Z$ | 36 | 6 | 24 |
| $\gamma h$ | 36 | 0 | 8 |
| $Zh$ | 60 | 6 | 12 |
| $ZZ$ | 48 | 12 | 36 |
| $W^+ W^-$ | 42 | 15 | 36 |
| $hh$ | 48 | 12 | 4 |

The [independent generator](../gluon-lepton-madloop/fusion.py) uses
MG5_aMC 3.8.1 with [model 1](../../../models/vars1.mdl) masses and
couplings, all six massive quarks, diagonal mixing, zero widths
and the Thomson charge. The calculations include every contributing
loop and its local rational term. There are no Born amplitudes.
No HEPCAT amplitude enters the reference.

## Normalization and controls

The [408 fixed-spin rows](helicity.csv) give twice the physical
helicities and the square summed over the two initial color labels.
The [21 averages](averaged.csv) divide the sum over all spin slots
by $4\times64$. Both tables omit the identical final-state factor
and use the original propagator order with $\mu=M_Z$.

The [matched complex coefficients](coefficients.csv) use the same
settings as the primary tables. The [native raw records](native-coefficients.csv)
also cover the second scale
$2M_Z$ and reversed internal order, both at quadruple integrand
precision. The finite, single and double pole coefficients multiply
$\mathrm{Tr}(T^aT^b)=\delta^{ab}/2$. We check the color projection
and the averaged MadLoop call for every scan. For $S=2$ for two
identical daughters and $S=1$ otherwise, the native fixed-spin square
in the raw records is $|f|^2/(32 S)$ with $f$ the tabulated finite
coefficient. Multiplication by $64 S$ gives the reported fixed-spin
square.

For comparison with the [Cartesian projections](../gluon-boson-reference/),
let $\lambda_i=h_i/2$ for a transverse state and use the same
$t=(\cos\theta,0,-\sin\theta)$ axis on both daughters. The MadLoop
transverse spin wavefunctions in order are

$$
 \frac{-\lambda_1 x-i y}{\sqrt{2}},\quad
 \frac{-\lambda_2 x+i y}{\sqrt{2}},\quad
 \frac{-\lambda_3 t+i y}{\sqrt{2}},\quad
 \frac{-\lambda_4 t-i y}{\sqrt{2}}.
$$

Each longitudinal state uses its own direction of motion.
The relative vertex sign for one external $Z$ and one Higgs is
fixed by the UFO couplings. For example $u\bar u\gamma$ carries
$+2ie/3$ and $u\bar u h$ carries $-im_u/v$. With the common vertex
sign convention of the Cartesian calculation this gives an overall
minus on the $Zh$ result, which cancels in the square.

## External mass shells

The [independent shell replay](matched.py) uses the external mass
squares in the scalar integrals as in the [charged-decay check](../charged-decay-madloop/).
When a calculated invariant lies within $10^{-9}$ GeV$^2$ of its
known shell it is restored to the input value. Other invariants and
all CutTools coefficients remain unchanged. The [native spin rows](native-helicity.csv)
and [native averages](native-averaged.csv) retain all unmodified
scalar inputs. Reversing the order and doubling the scale in those
native runs changes the largest fixed-spin square by at most
$6.41\times10^{-13}$ of the corresponding average. This stability
test alone misses a loss of accuracy for two massive final vectors.

The native $ZZ$ check at 800 GeV and $W^+W^-$ checks at 500 and
800 GeV differ from the independent signed calculation by as much
as $1.08\times10^{-7}$ of the largest spin square at each point.
After restoring the shells this falls below $7.09\times10^{-14}$
across all nonzero channels. For $\gamma h$, the charge-conjugation
null test, the absolute square differences are below $3.28\times10^{-35}$.
The native single and double pole coefficients stay below $7\times10^{-18}$.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md) and
absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/gluon-boson.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/gluon-boson-madloop/bosons.py" "$MG5" "$UFO"
~~~

Append `--reuse` to recompile the existing exports or `--replay` to read
the 105 raw logs and seven spin lists. The local archive is
`tests/results/gluon-boson-mg/gluon-boson-madloop-raw.zip`.
Regeneration works without a cache.
