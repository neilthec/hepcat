# Same-generation neutrino pair production

We extend the [neutral-current check](../neutral-pair-madloop/) to
$\nu_i\bar\nu_i\to\nu_i\bar\nu_i$ and
$\nu_i\bar\nu_i\to\ell_i^-\ell_i^+$ for each lepton generation.
[exchange.py](exchange.py) uses the same physical kinematics, model
1 masses, diagonal mixing, zero widths, real on-shell prescription
and Thomson charge. Each channel is checked at 500 and 800 GeV,
$\cos\theta=0.4$ and $-0.27$ respectively, at scales $M_Z$ and $2M_Z$.

The [neutrino](neutrino-helicity.csv) and [charged](charged-helicity.csv)
tables contain $|B|^2$ and the single pole and finite part of $2B^*V$.
The spins are doubled physical helicities with the incident neutrino
along $+z$, outgoing particle at positive $x$, and antiparticle last.
There is one physical beam spin. We check all 16 slots of the full
model and their sum against the generated unpolarized call. We report
the [neutrino sums](neutrino-averaged.csv) and [charged sums](charged-averaged.csv)
with the inactive incoming helicities removed from the averaging divisor.

## Calculation

MG5_aMC 3.8.1 in Feynman gauge supplies 84(+4) loops and 34 rational
terms for the neutrinos, 263(+2) loops and 58 rational terms for the
charged leptons. The [private UFO preparation](../charged-decay-madloop/decays.py)
removes the stock light-mass UV terms for the separate massive shifts
below. The private model name in the original run was Portal, equivalent
to FullDecays used here. We permute the lepton generations, including
their masses and Yukawa couplings, to keep one export per final-state
type. The complex interference and the two scalar-integral input
prescriptions are obtained as in the [neutral test](../neutral-pair-madloop/).
Files prefixed with `native-` retain the unmodified CutTools inputs.
No HEPCAT amplitude is used in the generator.

We capture the individual signed Born terms from the active
high-precision MadLoop buffer. In both processes the neutral
$s$-channel term enters with a minus sign in the generated color sum.
Its variation is given in the [neutral-current calculation](../neutral-pair-madloop/).
For identical neutrinos, the second term has the same fractional variation
with $t$ in place of $s$ in the $Z$ denominator.

For a charged final state the remaining terms are the charged-vector
and charged-scalar exchange of this independent Feynman calculation.
With $W=M_W^2$, $R_f,L_f$ the external residue shifts, and
$\delta T/v$ the [real tadpole shift](../closed-hhhh-madloop/),
their fractional variations are

$$
\begin{aligned}
D_W &= 2\delta g/g+L_\nu+L_\ell+\delta W/(t-W),\\
D_\phi &= D_W+2\delta m_\ell/m_\ell+R_\ell-L_\ell
           -\delta W/W-\frac{\delta T/v}{t-W}.
\end{aligned}
$$

The second line varies the two Yukawa couplings, switches the
charged external chirality and includes the potential contribution
to the scalar mass. We use the complete massive weak and photon
shifts, including the infrared contribution to the charged residue.
Each variation multiplies its own Born term. Its interference with
the complete Born amplitude is recorded separately in
[neutrino subtractions](neutrino-subtractions.csv) and
[charged subtractions](charged-subtractions.csv).

The code checks the absence of a double pole, the massive soft
single pole and the scale variation. The largest scale residual is
below $6.1\times10^{-16}$ in units of the spin-summed Born square.
In the same units the 60 fixed-spin interferences agree with the
[independent signed reference](../exchange-pair-reference/) within
$2.25\times10^{-14}$ for neutrinos and $8.52\times10^{-15}$ for charged
leptons. With the native invariants, the largest difference is
$5.01\times10^{-6}$ for electrons at 800 GeV.

## Reproduction

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath and absolute paths MG5 and UFO. Start at the repository root.

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/exchange-pair.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/exchange-pair-madloop/exchange.py" "$MG5" "$UFO"
~~~

Use `--reuse` to repeat the scans in the compiled projects or
`--replay` to repeat the subtractions from the 48 raw files.
The archive is local at
`tests/results/exchange-pair-mg/exchange-pair-madloop-raw.zip`.
A fresh run requires no existing logs.
