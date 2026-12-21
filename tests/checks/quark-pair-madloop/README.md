# Independent massive four-quark checks with MadLoop

[quark_pairs.py](quark_pairs.py) generates the 27 flavor families with
[model 1](../../../models/vars1.mdl) masses, equal kinematic and Yukawa
masses, diagonal mixing and zero widths. The incoming quark travels in
the positive z direction. The outgoing quark has positive x component
and polar cosine 0.4 at 500 GeV or $-0.27$ at 800 GeV. We repeat each
point at $\mu=M_Z,2M_Z$. The charge is defined at zero transfer.
We keep $g_s=1.117$ at both scales with six active massive flavors and
the $\overline{\mathrm{MS}}$ coupling subtraction, without decoupling.

| Data | Process | Fixed spins | Averages |
|---|---|---:|---:|
| [Neutral](helicity.csv) | $q\bar q\to Q\bar Q$, generations $i<j$ | 768 | [48](averaged.csv) |
| [Elastic](elastic-helicity.csv) | $q\bar q\to q\bar q$ | 384 | [24](elastic-averaged.csv) |
| [Partners](partners-helicity.csv) | $u_i\bar u_i\to d_i\bar d_i$ | 192 | [12](partners-averaged.csv) |
| [Charged](charged-helicity.csv) | $u_i\bar d_i\to u_j\bar d_j$, $i\ne j$ | 384 | [24](charged-averaged.csv) |

Beam and field identify the incident and outgoing quark, respectively.
For charged currents the antiquark is the down partner of that quark.
In every row the first three columns after the kinematics and twice the
physical helicities give the electroweak, interference and strong terms
in the Born square. Each of the four virtual blocks in decreasing powers
of $e$ gives the real and imaginary parts of $2B^* V$ for the single
infrared pole and finite coefficient, in that order. These are virtual
terms only. The fixed-spin columns sum all colors. The averages sum all
spins and divide by 36. Absent coupling orders are zero.

## Inputs to the comparison

We use MG5_aMC 3.8.1 with [MadLoop](https://arxiv.org/abs/1103.0621),
all Born orders and both QED and QCD loops. The command
`generate u u~ > t t~ QED=2 QCD=2 [virt=QED QCD]` is one example.
The [private massive model](../charged-decay-madloop/decays.py) omits
the UFO ultraviolet terms intended for massless light flavors. Our
original private copy was named Portal. The same setup here is named
FullDecays. The generated matrix elements include every contributing
loop and local rational term. We relabel full generations, including
partner masses and Yukawa couplings. There are no HEPCAT amplitudes
or other target values in the calculation.

| Export | Born | Loops | Local rational terms |
|---|---:|---:|---:|
| ut | 5 | 611(+3) | 121 |
| ub | 7 | 787(+3) | 154 |
| dt | 7 | 787(+3) | 155 |
| db | 5 | 611(+3) | 120 |
| tt | 10 | 1150(+6) | 244 |
| bb | 10 | 1150(+6) | 240 |
| tb | 7 | 787(+3) | 155 |
| udtb | 2 | 248 | 34 |

[The probe](capture.py) retains the imaginary part of each color
interference before the usual real projection, including the local
terms. We independently sum the orders, verify the averaged MadLoop
call, require status 120, and check the single poles against the
massive soft factors. The double poles vanish. We use CutTools
quadruple integrands with the [external shell replay](../charged-decay-madloop/).
The [native diagnostic rows](native.csv) and [residuals](native-checks.csv)
use unmodified scalar inputs for six neutral channels, the ut and ub
exports. The original two scans of those slots projected the real and
imaginary terms separately. The combined probe reproduces both
projections in one run.

## Local corrections

[quark_terms.py](quark_terms.py) constructs the counterterms from
independent two-component tree currents, the real on-shell
[electroweak shifts](../charged-pair-full-madloop/), and the
[charged-current shifts](../semileptonic-current-madloop/). We retain
the separate Yukawa variations at each charged scalar endpoint and the
external-phase conversion at an open top cut. In the
$S=\delta_{21}\delta_{34}$ and $O=T^a_{21}T^a_{34}$ basis the norms
are 9 and 2. The crossed singlet and octet, including exchange signs,
are $-S/3-2O$ and $-4S/9+O/3$. Strong coupling renormalization adds
$-7g_s^2\Delta_{\rm UV}/(16\pi^2)$ times the strong Born amplitude.
The scale test includes that same beta coefficient at fixed $g_s$.
We retain the bare interferences, shifts, phase and rational piece
in the subtractions file for every group.

The native UFO includes the local gluon-bubble mass term in the b and
t slots. Its other four slots use the mass-independent vertex.
For the four masses assigned to these light slots, the additional
local amplitude for a gluon exchange with invariant $k^2$ is

$$
 -\frac{2g_s^2}{16\pi^2}\,
 \frac{\sum_{i\,\mathrm{light\ slots}}m_i^2}{k^2}\, B_g(k^2).
$$

We include both annihilation and transfer where present. In
[rational.py](rational.py) a second generated probe applies the
native b and t vertex to the other four slots in the $u\to c$
example. [The explicit check](rational.csv) covers all 32 spin
rows at $\mu=M_Z$. No installed model is changed.

## Results and replay

Normalized to the spin and color averaged Born square, the largest
absolute differences from the [separate Feynman calculation](../quark-pair-reference/)
for the 1,728 fixed spin rows and 108 averages are $1.29\times10^{-12}$
and $3.72\times10^{-14}$. The Born projection, soft pole and scale
tests close to $4.28\times10^{-14}$, $1.86\times10^{-14}$ and
$1.89\times10^{-13}$. The explicit rational check closes to
$2.10\times10^{-14}$. By contrast, the native scalar inputs can
miss a soft pole by 3.27 and the finite answer by 207.4 in these
units. We report these diagnostics separately.

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/quark-pair.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/quark-pair-madloop/quark_pairs.py" "$MG5" "$UFO"
python3 -B "$root/tests/checks/quark-pair-madloop/rational.py"
~~~

Append `--reuse` to the first command for an existing export, or
`--group neutral`, `--group elastic`, `--group partners` or
`--group charged` for a subset. The rational test requires the neutral
sample. Append `--replay` to both commands for raw records in
the working directory. The original archive with the split-projection
diagnostics is
`tests/results/quark-pair-mg/quark-pair-madloop-raw.zip`.
A new calculation does not depend on this archive. Last digits may
change with the compiler and reduction library.
