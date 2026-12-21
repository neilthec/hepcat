# Full virtual electroweak correction to charged-pair annihilation

The 21 channels are $e\to\mu$, $e\to\tau$, $\mu\to\tau$ in pair
labels, plus all combinations of the three charged lepton pairs
annihilating into six quark pairs. [currents.py](currents.py) evaluates
the complete one-loop electroweak correction, including photons and
all closed loops. The [virtual gluon contribution](../pair-gluon-madloop/)
is separate.

We use the [model 1 inputs](../../../models/vars1.mdl), pole masses
in kinematics and Yukawa couplings, zero widths, diagonal mixing and
the Thomson charge. The incoming negative lepton travels along $+z$.
The outgoing fermion lies in the $xz$ plane at positive $x$.
The two points are $(\sqrt{s},\cos\theta)=(500,0.4),(800,-0.27)$ with
$\mu=M_Z,2M_Z$ in GeV. Each [spin row](helicity.csv) gives twice the
physical helicities in particle, antiparticle order for both pairs.
The columns contain the final color sum of $|B|^2$ and the complex
interference $2B^*V$ at the single infrared pole and finite order.
The [84 averages](averaged.csv) sum over final spins and average over
the four incoming spins.

## Independent calculation

[MadLoop](https://arxiv.org/abs/1103.0621) in MG5_aMC 3.8.1 generates
the virtual corrections in Feynman gauge. All three exports retain the
four Born terms. The distinct lepton, up and down samples have
385(+3), 443(+3) and 443(+3) loops and 79, 88 and 87 local rational
terms respectively. We use the [neutral-pair parameter permutations](../neutral-pair-madloop/)
to change complete generations, including partner masses. There is
one copy of every flavor. We use the
[private massive subtraction setup](../charged-decay-madloop/decays.py)
to replace only the UV terms intended for massless light fermions.
The original generation used the private name Portal, equivalent to
the FullDecays copy here. No HEPCAT amplitudes or target values are
used in the generator.

For the counterterms we compute the spin-resolved Born amplitude
independently. The two spinor components have magnitudes
$\sqrt{E+p}$ and $m/\sqrt{E+p}$ with $E=\sqrt{s}/2$.
The initial and final chiral currents are formed in their respective
pair frames and the final current is rotated through $\theta$.
For $a=L,R$ put $A_L=T_3-Qs_W^2$, $A_R=-Qs_W^2$. The two chiral
couplings are $eQ$ and $eA_a/(s_Wc_W)$. The products of the currents
at both ends multiply the photon and Z denominators. In the same
basis the Higgs couples to opposite spinor components. The
neutral-scalar exchange equals the longitudinal contribution

$$
 B_\chi=-\frac{s\,J_{i,Z}^0 J_{f,Z}^0}{M_Z^2(s-M_Z^2)}.
$$

We vary the couplings, denominators and external residues at fixed
external spinors. Each vector current receives its own chiral field
shift. Each scalar current receives
$\delta m/m-\delta v/v+(\delta Z_L+\delta Z_R)/2$.
The unphysical scalar mass shift is
$\delta M_Z^2-\delta T/v$ with the [real tadpole](../closed-hhhh-madloop/).
[Subtractions](subtractions.csv) reports the raw MadLoop interference,
real on-shell pole and finite shifts, and the separate phase conversion.

## External top phase

Only the top has a charged-current cut at its mass. We give the
[absorptive residue transfer](../charged-decay-madloop/residues.md)
explicitly so the imaginary part can be compared with the prescription
using real residues in the physical-spin calculation.
Let $B_L$ contain the left-handed top part of the metric vector
exchanges and half of both scalar exchanges. Denote the two residue
conventions by F and U as in the linked calculation. We add to the
imaginary interference

$$
 2 N_c B\,\operatorname{Im}\!\left[
 B_L(\delta Z_L^F-\delta Z_L^U)
 + B_\chi\left(\frac{\delta m_t}{m_t}
 +\left(\frac{A_L}{A_L-A_R}-\frac12\right)
   (\delta Z_R^U-\delta Z_L^U)\right)\right].
$$

To see the second term, compare the two variations of the same
longitudinal amplitude. The scalar has one top Yukawa coupling and
a mean residue. The temporal axial current has the top residue
$(A_L\delta Z_L-A_R\delta Z_R)/(A_L-A_R)$ and no Yukawa factor.
The right residue and pole mass have the same absorptive parts in
the two conventions. Their difference thus leaves precisely the
displayed terms. This changes only an imaginary virtual quantity.
It neither changes the observable real interference nor treats the
unstable top decay.

## Controls

For the infrared prediction let $F_{ij}=\chi_{ij}\coth\chi_{ij}$
with $\cosh\chi_{ij}=p_i\cdot p_j/(m_i m_j)$ at positive energies.
Replace $\chi_{ij}$ in the numerator by $\chi_{ij}-i\pi$ for
the two timelike pairs. The massive single pole relative to the
Born square is

$$
 \frac{e^2}{4\pi^2}\big[
 Q_i^2(F_{12}-1)+Q_f^2(F_{34}-1)+2Q_iQ_f(F_{13}-F_{14})\big].
$$

The driver checks each Born square, the absence of a double pole,
this complex soft pole and the scale variation by $\log(4)$ times
the pole. The [main tables](helicity.csv) use the
[on-shell scalar invariants](../charged-decay-madloop/decays.py)
restored at the known external masses. The
[native spins](native-helicity.csv) and [native averages](native-averaged.csv)
keep the original CutTools inputs. On this grid the latter occasionally
classify a soft integral as finite. The [pole checks](pole-checks.csv)
therefore label the native data independently, using the maximum
absolute pole residual across all spins and the average, divided by
the averaged Born square. The tolerance is $10^{-11}$.

The largest difference from the [independent signed Feynman
calculation](../charged-pair-full-reference/) after forming the
interference is $7.20\times10^{-14}$ for 1,344 individual spins
and $1.77\times10^{-14}$ for 84 averages, both normalized to the
corresponding averaged Born square. The scale residual is below
$1.68\times10^{-15}$. All primary rows pass the pole test.
Fourteen of 84 native point and scale combinations fail that test.
The largest native component differences are 11.01 for fixed spins
and 4.09 for averages in the same units. The native diagnostics
cannot be used for validation at these points.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/charged-pair-full.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/charged-pair-full-madloop/currents.py" "$MG5" "$UFO"
~~~

Append `--reuse` to repeat the scans from compiled projects or
`--replay` to repeat the subtractions from all 168 raw logs.
The local archive is
`tests/results/charged-pair-full-mg/charged-pair-full-madloop-raw.zip`.
A fresh generation needs no cache.
