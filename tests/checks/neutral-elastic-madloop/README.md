# Neutral elastic and double-Higgs channels in MadLoop

We use the [same scattering conventions](../neutral-boson-madloop/)
as for the twelve induced neutral processes. The initial pair is ZZ
and the final pair is ZZ or hh. Each [fixed spin](helicity.csv)
gives twice the four physical helicities, $|B|^2$, and the complex
$2 B^* V$ for the single pole and finite term. The [averages](averaged.csv)
divide by the nine initial spin states. We remove the identical
final-state divisor from the generated squares. There is no phase
space or flux factor.

[elastic.py](elastic.py) drives MG5_aMC 3.8.1 in Feynman gauge
with the [private massive subtraction setup](../charged-decay-madloop/decays.py).
We retain all the model 1 fermion masses, Yukawa couplings and native
rational terms. Flavor mixing is diagonal, the charge is the Thomson
charge and widths vanish. At $\mu=M_Z$ the three points
$(\sqrt{s},\cos\theta)$ are $(300,0.3),(500,-0.4),(800,0.27)$ in
GeV. For both processes we use the [complex interference
probe](../neutrino-boson-madloop/virtual.py) and the
[scalar input replay](../charged-decay-madloop/decays.py). The
[bare results](subtractions.csv) and the externally evaluated
on-shell shifts are separate. No HEPCAT amplitude or fitted term
enters the calculation.

## Fixed-kinematics counterterms

Let $z=M_Z^2$, $h=M_h^2$, and write $t=\delta T/v$ with the
[tadpole sign of the scalar check](../closed-hhhh-madloop/).
At each Z leg include $\delta Z_{ZZ}/2$ and at each h leg include
$\delta Z_{hh}/2$. In the elastic process all three exchanges are
through the Higgs. The two couplings and their denominator add

$$
 2\left(\frac{\delta z}{z}-\frac{\delta v}{v}\right)
   +\frac{\delta h}{q^2-h}.
$$

For $ZZ\to hh$ the contact contributes $\delta z/z-2\delta v/v$.
The s-channel Higgs term adds $(\delta h+t)/h+\delta h/(s-h)$ to that
combination. The crossed exchange contains a metric part and a
scalar part. For $G=e/(s_Wc_W)$, their respective fractional shifts are

$$
 2\left(\frac{\delta z}{z}-\frac{\delta v}{v}\right)
     +\frac{\delta z}{q^2-z},
 \qquad
 2\frac{\delta G}{G}+\frac{\delta z-t}{q^2-z}.
$$

The [projection tests](checks.csv) compare each fixed tree square
to its independent value and require cancellation of the simple pole.
There is no infrared pole in either process.

MadLoop reports three Born terms, 666(+15) loops and 103 rational
terms in the elastic channel, and six Born terms, 939(+7) loops
and 166 rational terms for double-Higgs production. The largest
absolute difference from the [independent Feynman calculation](../neutral-elastic-reference/)
across the 270 fixed-spin rows is $6.24\times10^{-13}$ when
normalized to the associated averaged Born square. The tree and
pole checks give $7.47\times10^{-14}$ and $3.58\times10^{-14}$
in the same units.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/neutral-elastic.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/neutral-elastic-madloop/elastic.py" "$MG5" "$UFO"
~~~

Append `--reuse` to rebuild existing exports or `--replay` to read
the saved records. The local archive is
`tests/results/neutral-elastic-mg/neutral-elastic-madloop-raw.zip`.
A new calculation does not require any cache.
