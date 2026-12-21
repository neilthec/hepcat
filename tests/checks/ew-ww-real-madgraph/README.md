# MadGraph check of real photon emission with a W pair

For $\ell^-\ell^+\to W^-W^+\gamma$ we evaluate the **complete** real
tree from MadGraph5_aMC 3.8.1. Its 28 diagrams in Feynman gauge
include the Goldstone contributions. All of them enter the same
coherent amplitude. This fixture checks real emission point by
point, before subtraction or integration.

* [helicity.csv](helicity.csv) gives the squared amplitude in
  GeV$^{-2}$ for 72 physical twice-helicity choices per point.
  The order is $\ell^-,\ell^+,W^-,W^+,\gamma$.
* [averaged.csv](averaged.csv) gives MadGraph’s unpolarized result
  at each of the 24 points. Summing the fixed-spin results and
  dividing by four agrees to $3.6\times10^{-16}$ relatively.
* A separate copy of MadGraph’s helicity routine replaces the
  photon polarization by $k/E_\gamma$. The largest absolute Ward
  amplitude divided by the square root of the unpolarized squared
  amplitude was $1.01\times10^{-14}$ or less.

## Inputs

The beam labels `e`, `m`, `l` select the charged leptons from model 1.
We relabel the lepton mass and Yukawa mass together in the external
reference, with massless neutrinos and no mixing. The `x` sample sets
both masses to 35 GeV to expose lepton mass effects. We use zero
widths and $M_Z=M_W/\sqrt{1-\sin^2\theta_W}$.

In the center of mass, `energy` is $\sqrt{s}$ in GeV. The photon
travels along $+z$ with energy
$r(s-4M_W^2)/(2\sqrt{s})$. The negative lepton has polar cosine
`z` and azimuth `phi` in radians. In the W pair rest frame, the $W^-$
has positive $p_x$, zero $p_y$ and polar cosine `c` with respect
to the photon. Boost the W pair along $-z$ with speed
$E_\gamma/(\sqrt{s}-E_\gamma)$ to return to the collision frame.

## Reproduction

Use the [electroweak UFO and MadGraph installation](../sm-loop-madloop/README.md).
Run from the repository root with absolute paths without spaces.

```sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/ew-ww-real-madgraph"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/ww-real.XXXXXX")
cd "$work"
python3 "$ref/real.py" "$MG5" "$UFO"
```

Use `--reuse` to rebuild the probe in its generated project or `--replay`
to regenerate both tables and repeat the checks from the four raw
MadGraph outputs.
