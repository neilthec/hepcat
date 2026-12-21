# Semileptonic charged-current interference

[semileptonic.py](semileptonic.py) evaluates the electroweak and virtual
gluon corrections to $\nu_i\ell_i^+\to u_j\bar d_j$ and
$\bar\nu_i\ell_i^-\to\bar u_jd_j$ for all three lepton and three
quark generations. In the tables, lowercase beam and field letters
identify the charged lepton and up quark of the first process.
Capital letters indicate the second process. The incoming neutral
particle travels along $+z$. The final up quark or antiquark goes
toward positive $x$ with cosine measured from $+z$. The [driver](current.f)
uses $(\sqrt{s},\cos\theta)=(500,0.4),(800,-0.27)$ at
$\mu=M_Z,2M_Z$ in GeV.

The [electroweak](ew-helicity.csv) and [gluon](qcd-helicity.csv)
tables contain 576 spins each. They give the color sum of $|B|^2$
and the single pole and finite part of $2B^*V$, including their
imaginary parts. The physical helicities are doubled and follow
the particle order above. In the [EW](ew-averaged.csv) and
[QCD](qcd-averaged.csv) averages we divide the sum by two for the
initial charged lepton. We check all 16 MadLoop slots, the vanishing
of the eight inactive helicity combinations and the original MadLoop
spin sum before forming the physical average.

## Independent calculation

MG5_aMC 3.8.1 in Feynman gauge generates two Born terms of opposite
current structure for each charge, with 172 loops and 30 rational
terms at electroweak order and two loops and two rational terms at
gluon order. We keep the [model 1 inputs](../../../models/vars1.mdl),
zero widths, Thomson charge, diagonal mixing and $g_s=1.117$.
We generate both charges separately and [permute entire generations](../neutral-pair-madloop/portal.py)
with their pole and Yukawa masses. Every closed species occurs once.
The [private UFO copy](../charged-decay-madloop/decays.py) replaces
the UV terms intended for massless light fermions by independent
massive shifts. Its original private name was Portal. The script
uses the equivalent FullDecays copy. No HEPCAT amplitude or target
value enters this calculation.

We retain the two signed tree amplitudes in the high-precision
MadLoop buffer. Two auxiliary calls to the same scalar routine with
one Yukawa coupling set to zero split the scalar into its up and
down parts. Their sum is checked against the unmodified scalar
amplitude. The vector and each scalar part interfere with the whole
tree after varying couplings, masses and external fields at fixed
external momenta.

Write $w=M_W^2$, $g=e/s_W$, $L_a,R_a$ for the real chiral residue
shifts and $D_a=\delta m_a/m_a$. The [real tadpole](../closed-hhhh-madloop/)
enters the scalar mass variation. The fractional variations are

$$
\begin{aligned}
 C &= 2\delta g/g+\tfrac12 L_\nu+\delta w/(s-w),\\
 Y &= C+D_\ell+\tfrac12 R_\ell-\delta w/w-(\delta T/v)/(s-w),\\
 D_W &= C+\tfrac12(L_\ell+L_u+L_d),\\
 D_{\phi,u} &= Y+D_u+\tfrac12(R_u+L_d),\\
 D_{\phi,d} &= Y+D_d+\tfrac12(L_u+R_d).
\end{aligned}
$$

For the gluon set, only the quark field and mass shifts contribute.
The [EW](ew-subtractions.csv) and [gluon](qcd-subtractions.csv) records
give the bare interference including rational terms, the three
separate variations and the absorptive transfer.

The top is the only quark with a charged decay cut at its mass.
For this external state we [transfer the absorptive part](../charged-decay-madloop/residues.md)
between the two real residue prescriptions. With $F,U$ as in the
linked derivation, add $\operatorname{Im}(L_t^F-L_t^U)/2$ times
the vector and bottom Yukawa terms, and
$\operatorname{Im}[D_t^F+(R_t^F-L_t^U)/2]$ times the top Yukawa
term, to the imaginary amplitude before interference. The shifts in
this step are the complex residues before taking real parts. This
leaves the real interference unchanged.

## Pole and finite checks

At positive energies put $\cosh\chi_{ij}=p_i\cdot p_j/(m_i m_j)$
and $F_{ij}=(\chi_{ij}-i\pi\,\delta_{i3}\delta_{j4})\coth\chi_{ij}-1$
for $i<j$. The predicted complex interference poles relative to the
Born square are

$$
 \frac{e^2}{4\pi^2}\left(\frac23 F_{23}+\frac13 F_{24}
                        -\frac29 F_{34}\right),\qquad
 \frac{g_s^2 C_F}{4\pi^2} F_{34}.
$$

We check these relations, the absence of a double pole and the change
of the finite term by $\log(4)$ times the pole when doubling $\mu$.
All residuals below are divided by the averaged Born square. The scale
residuals are below $3.57\times10^{-16}$ and $6.01\times10^{-15}$
respectively. For the primary comparison we [restore known external
mass squares](../charged-decay-madloop/) in scalar integrals.
The largest differences from the [signed Feynman reference](../semileptonic-current-reference/)
after forming the interference are

| Order | Fixed spins | Averages |
|---|---:|---:|
| EW | $2.52\times10^{-14}$ | $1.38\times10^{-14}$ |
| QCD | $2.00\times10^{-14}$ | $1.15\times10^{-14}$ |

The [native EW](native-ew-helicity.csv) and [native gluon](native-qcd-helicity.csv)
diagnostics retain the unmodified scalar inputs. For each order, both
variants pass the pole check at all 72 point and scale combinations
within $10^{-11}$, as recorded for [EW](ew-pole-checks.csv) and
[QCD](qcd-pole-checks.csv). The largest changes of finite components
are $2.77\times10^{-5}$ and $6.44\times10^{-6}$ respectively.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/semileptonic-current.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/semileptonic-current-madloop/semileptonic.py" "$MG5" "$UFO"
~~~

Append `--reuse` to scan compiled projects or `--replay` to recompute the
subtractions from the 288 raw logs. The local archive is
`tests/results/semileptonic-current-mg/semileptonic-current-madloop-raw.zip`.
Fresh generation needs no cache.
