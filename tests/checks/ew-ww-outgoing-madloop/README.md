# MadLoop check of the outgoing W pair vertices

For $e^-e^+\to W^-W^+$ we require exactly three attachments to the
loop, a $W^-$, a $W^+$ and one of $\gamma,Z,h$ from the incoming pair.
The [generator](outgoing.py) fixes the species on every internal line.
This excludes fermions, Goldstones and ghosts, as well as corrections
to the incoming lepton vertex or the neutral two-point functions.

| Sector | Internal lines | Neutral attachment | Number |
| --- | --- | --- | ---: |
| `photon` | $WW\gamma$ | $\gamma,Z,h$ | 3 |
| `weak` | $WWZ$, $WWh$ | $\gamma,Z,h$ | 6 |
| `mixed` | $WZZ$, $Whh$, $WZh$ and $WhZ$ | $h,h,Z,Z$ respectively | 4 |
| `pair` | $WW$, $ZZ$, $hh$ | $\gamma,Z,h$ for $WW$, otherwise $h$ | 5 |
| `single` | $W\gamma$, $WZ$, $Wh$ | $\gamma,Z$ for $W\gamma,WZ$, otherwise $h$ | 10 |

In `pair` both outgoing particles attach at the quartic interaction.
In `single` just one does, so each entry occurs for either choice of
the outgoing W. These counts are MadLoop diagrams before integral
reduction. Each includes the couplings of the neutral attachment.
The interference uses all four Born diagrams, including the neutrino.

## Comparison

We use the [incoming neutral vertex setup](../ew-ww-neutral-madloop/README.md)
and its two projections of the CutTools result. MadLoop in Feynman
gauge gives the dual contractions of the selected physical species.
We use the four-dimensional numerator with continued denominators,
including $R_1$. Every selected set must contain zero $R_2$ and UV
vertices. Compare the projected coefficients before massive longitudinal
terms, finite angular shifts and on-shell subtractions. These partial
interferences alone have no interpretation as a cross section.

The 3,240 entries in [helicity.csv](helicity.csv) use twice-helicities
of $e^-,e^+,W^-,W^+$ in physical order. We evaluate all 36 choices
at each of three energies (400, 500 and 750 GeV) and three cosines
($-0.64$, $0.3$ and $0.79$), measuring the outgoing $W^-$ angle from
the electron. Beam `e` uses the electron mass in model 1.
Beam `x` sets both its mass and Yukawa mass to 35 GeV. We use
$\mu=M_Z$, zero widths and diagonal quark mixing. For Born amplitude
$B$ and loop contribution $V$, the final six columns give $|B|^2$,
the double pole (zero), the real single pole, the real and imaginary
finite parts and the imaginary single pole of $2B^*V$. This projection
is insensitive to $V$ wherever $B=0$.

The [90 spin averages](averaged.csv) come from separate calls summing
over final spins and averaging over the four initial spin choices.
The program cross-checks them against the fixed-spin sum. All
MadLoop calls returned status 120. Reversing the reduction order and
doubling the scale checked each component, including the shift
$\log(4)$ times the complex single pole. The largest residual in
these two controls was below $3.55\times10^{-16}$ in units of the
spin-averaged Born square.

For $WW\gamma$ we test the [external mass shell replay](../ew-ww-current-madloop/current.py).
Only the invariant at the scalar integral interface is restored to
the known external squared mass within $10^{-9}$ GeV$^2$.
Increasing this window tenfold did not change any entry. The
[unmodified fixed-spin](native-photon-helicity.csv) and
[averaged](native-photon-averaged.csv) photon results differ from
the main tables by less than $1.36\times10^{-14}$ in the same units
in either real or imaginary component. All other groups use the
unmodified integral inputs throughout.

## Reproduction

Use [MadGraph5_aMC 3.8.1 and the electroweak UFO](../sm-loop-madloop/README.md).
Run from the repository root with absolute paths without spaces.
The generator builds in an empty directory, separate from MadGraph.
It reads no HEPCAT expressions or numerical results.

```sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/ew-ww-outgoing-madloop"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/ww-outgoing.XXXXXX")
cd "$work"
python3 "$ref/outgoing.py" "$MG5" "$UFO"
```

Use `--reuse` to rebuild the probes in already generated projects or
`--replay` to regenerate the four tables from the saved raw results.
