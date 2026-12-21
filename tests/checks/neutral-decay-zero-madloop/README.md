# On-shell zeros in five one-loop decays

[MadLoop](zeros.py) generates the full on-shell decays in Feynman gauge
with the [electroweak UFO](../sm-loop-madloop/README.md). The calculation
uses the native loop-induced mode. There are no Born amplitudes or UV
vertices for these channels. No HEPCAT amplitudes, coefficients or
helicity rules enter this calculation.

| Channel | Decay | Loops | Local $R_2$ terms | Largest finite $\lvert f\rvert$ in GeV |
|---|---|---:|---:|---:|
| ne | $h\to\nu_e\bar\nu_e$ | 7 | 0 | $5.22\times10^{-18}$ |
| nm | $h\to\nu_\mu\bar\nu_\mu$ | 7 | 0 | $5.22\times10^{-18}$ |
| nl | $h\to\nu_\tau\bar\nu_\tau$ | 7 | 0 | $5.21\times10^{-18}$ |
| aa | $Z\to\gamma\gamma$ | 44 | 0 | $1.85\times10^{-17}$ |
| gg | $Z\to gg$ | 12 | 6 | $1.34\times10^{-16}$ |

The table rounds upper bounds upward. In the gluon row $f$ multiplies
$\mathrm{Tr}(T^aT^b)=\delta^{ab}/2$. Across all five processes the largest
absolute single pole was below $4.17\times10^{-17}$ GeV. Every double
pole was zero. These finite-precision checks complement the
[exact on-shell identities](../neutral-decay-zero-reference/README.md).
They establish no constraint on virtual external legs.

## Inputs

Use model 1 pole masses, equal Yukawa masses, zero widths, a unit
flavor mixing matrix, $e=0.31333$, $s_W=0.474$ and $g_s=1.117$.
All three neutrinos are massless. Their charged partners have masses
0.0005, 0.105 and 1.777 GeV. The quark masses in $(d,u,s,c,b,t)$ order
are 0.0047, 0.00216, 0.095, 1.3, 4.2 and 172.5 GeV. The driver writes
the model values to the card and its compiled Fortran include in the
private export. This avoids seven-digit rounding of the double-precision
inputs in MadEvent. It checks the loaded parent mass, electroweak masses,
top mass, two couplings and scale before accepting results.

In the parent rest frame the first daughter has polar cosine 0.60 or
$-0.27$ and azimuth zero. We use $\mu=M_Z,2M_Z$ for both parents. The
[probe](decay.f) calls CutTools with quadruple-precision integrands in
modes 4 and 5, both with helicity and loop filters disabled. The OneLOop
threshold after initialization is $10^{-10}$ GeV$^2$. The driver requires
status 120 for each spin and for the independent spin sum.

## Data

The [288 fixed-spin rows](helicity.csv) store twice the spin projections
of the parent and daughters in decay order. The six real and imaginary
entries give the complex color-flow coefficient
$f+a/\epsilon+b/\epsilon^2$ in GeV. The last three columns are the
native MadLoop square and its first two pole coefficients in GeV$^2$,

$$
 k \left( |f|^2,\quad 2\operatorname{Re}(f^*a),\quad
  |a|^2+2\operatorname{Re}(f^*b)\right).
$$

Here $k=1$ for the neutrino pairs, $1/2$ for the identical photons
and $1$ for gluons, since the color norm of 2 cancels the identical
factor. The [40 separate spin sums](averaged.csv) average over the
parent spins. Each row keeps its raw residual. The driver checks all
complex coefficients against $10^{-12}$ GeV and all squared entries
against $10^{-24}$ GeV$^2$ in absolute value. It also checks the
color-flow normalization and spin sums relatively.

## Reproduction

From the checkout root, use absolute paths without spaces.

~~~sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/neutral-decay-zero-madloop"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/decay-zero.XXXXXX")
cd "$work"
python3 "$ref/zeros.py" "$MG5" "$UFO"
~~~

Use `--reuse` to rebuild existing probes and `--replay` to repeat
the checks from the forty raw logs and five spin configuration files.
