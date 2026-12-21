# Charged-current annihilation with two lepton generations

[charged_current.py](charged_current.py) computes the independent
MadLoop interference for all six ordered choices
$\nu_i\ell_i^+\to\nu_j\ell_j^+$ with $i\ne j$ in $e,\mu,\tau$.
The [driver](current.f) places the incoming neutrino on $+z$
and the outgoing neutrino at positive $x$. We take
$(\sqrt{s},\cos\theta)=(500,0.4),(800,-0.27)$ at scales $M_Z$
and $2M_Z$ in GeV. All [model 1](../../../models/vars1.mdl) masses
are kept in kinematics and interactions. We use diagonal flavor
mixing, the Thomson charge and zero widths.

The [96 spin entries](helicity.csv) give the Born square, the complex
single pole and the complex finite term of $2B^*V$. The spin columns
are twice the physical helicities. Both neutrinos have $h=-1$.
We check all 16 generated slots, including the inactive ones, and
their sum against the MadLoop call. The [24 averages](averaged.csv)
sum the two final charged helicities and divide by two for the
incident charged lepton.

## Calculation and controls

We use the [massive electroweak reference setup](../exchange-pair-madloop/)
in MG5_aMC 3.8.1. The private UFO retains the two Born terms, all
150 electroweak loops, and 30 local rational terms. The original
export used the private name Portal. The equivalent FullDecays copy
used by the script removes the stock UV terms intended for massless
light fermions. The independent real on-shell shifts include every
massive species. We export a single electron to muon process in
Feynman gauge. For each ordered pair we permute the complete lepton
generations along with their pole and Yukawa masses. No HEPCAT
amplitudes are used in this calculation.

Let $W=M_W^2$, $g=e/s_W$, $L_a,R_a$ denote field shifts, and
$\delta T/v$ the [tadpole variation](../closed-hhhh-madloop/).
Capture the vector and charged-scalar Born terms separately in the
high-precision MadLoop buffer, with their common sign.
Their fractional variations at fixed external momenta are

$$
\begin{aligned}
 D_W &=2\delta g/g+\frac{\delta W}{s-W}
      +\frac12\sum_{a=i,j}(L_{\nu_a}+L_a),\\
 D_\phi &=D_W-\frac{\delta W}{W}-\frac{\delta T/v}{s-W}
      +\sum_{a=i,j}\left[\frac{\delta m_a}{m_a}
                     +\frac{R_a-L_a}{2}\right].
\end{aligned}
$$

The [subtraction table](subtractions.csv) separates the unrenormalized
interference including rational terms from the two variations. Both
variations interfere with the complete Born amplitude.

The two charged legs give a spacelike cusp.
With $\cosh\chi=(p_2\cdot p_4)/(m_i m_j)$, the complex interference
pole divided by the Born square must be
$e^2(\chi\coth\chi-1)/(4\pi^2)$. It is real. We check this identity
in each spin slot, the vanishing of the double pole and the finite
change by $\log(4)$ times the single pole when the scale doubles.
The scale residual is below $4.23\times10^{-16}$ of the averaged
Born square.

For the primary tables we restore the known external mass squares at
the scalar integrals, as in the [charged decays](../charged-decay-madloop/).
The [native spin rows](native-helicity.csv) and
[native averages](native-averaged.csv) use unmodified scalar inputs.
All 24 points and scale combinations pass the [soft pole test](pole-checks.csv)
under both prescriptions. The largest change in a finite component
is below $1.83\times10^{-5}$ of the averaged Born square.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md),
Python with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/leptonic-current.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/leptonic-current-madloop/charged_current.py" "$MG5" "$UFO"
~~~

Append `--reuse` to repeat the scans in a compiled project or
`--replay` to recalculate the subtractions from the 48 raw logs.
The local archive is
`tests/results/leptonic-current-mg/leptonic-current-madloop-raw.zip`.
Regeneration requires no previous logs.
