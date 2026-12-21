# MadLoop check of the four-point W pair products

We attach the incoming electron, positron, outgoing $W^-$ and $W^+$
**directly** to the loop. Four cubic interactions give a box.
One quartic interaction and two cubic interactions give a triangle
with both W bosons at a common corner. The latter is distinct from the
[correction to an outgoing three-point vertex](../ew-ww-outgoing-madloop/README.md)
because the incoming spinors now attach separately.

The [filter](box.py) requires all four signed external PDGs and counts
every internal line. We keep only electrons, electron neutrinos,
photons, $Z$, $W$ and Higgs bosons. Let $N,N'$ denote any of
$\gamma,Z,h$. The following entries specify particle content.
MadLoop generates the allowed orderings and signs.

| Sector | Internal particles | Count |
| --- | --- | ---: |
| `one` | $eWNN'$ and $\nu_e WWN$ | $18+3$ |
| `two` | $e\nu_e WN$ | $6$ |
| `three` | $ee\nu_e N$ and $e\nu_e\nu_e W$ | $3+1$ |
| `contact` | $e\gamma\gamma$, $e\gamma Z$, $eZZ$, $ehh$, $\nu_e WW$ | $1+2+1+1+1$ |

All 37 contributions interfere with the complete four-term tree.
We use the [same model, spin basis and projection procedure](../ew-ww-neutral-madloop/README.md)
as for the incoming vertices. In Feynman gauge the vector lines
give the dual contractions of the selected physical species. We
compare the four-dimensional numerator with dimensionally continued
denominators, including $R_1$. The generator verifies zero local
$R_2$ and UV vertices. This comparison precedes the massive
longitudinal terms, finite angular shifts and counterterms.
The isolated terms have no interpretation as a cross section.

## Projection tables

We use $\sqrt{s}=400,500,750$ GeV and $\cos\theta=-0.64,0.30,0.79$
relative to the incoming electron and outgoing $W^-$. The physical
beam (`e`) uses the model 1 electron mass of 0.0005 GeV. For the
diagnostic beam (`x`) both its mass and its Yukawa mass are 35 GeV.
All widths vanish, quark mixing is diagonal and $\mu=M_Z$.

* [helicity.csv](helicity.csv) has 2,592 projections. Twice-helicities
  in physical order are $e^-,e^+,W^-,W^+$. For tree $B$ and selected
  virtual amplitude $V$, the final six columns give $|B|^2$, the
  double pole, the real single pole, the real and imaginary finite
  coefficients and the imaginary single pole of $2B^*V$. A zero
  Born amplitude makes this interference insensitive to the loop.
* [averaged.csv](averaged.csv) has 72 separate results summed over
  outgoing spins and averaged over the two incident spins. Each is
  checked against the 36 corresponding fixed-spin rows summed and
  divided by four.

The [shared driver](../ew-ww-outgoing-madloop/outgoing.py) uses
quadruple precision CutTools integrands and checks status 120 at
every point. The double pole vanishes. Reversing the reduction
order checks each Laurent coefficient. Doubling the scale shifts
the finite coefficient by $\log(4)$ times the complex single pole.
The largest residual in either control was below $4.54\times10^{-15}$
in units of the spin-averaged Born square.

## On-shell invariants

Roundoff in $E^2-|\mathbf p|^2$ is especially important for a light
external charged particle. We keep the [native fixed-spin](native-helicity.csv)
and [native averaged](native-averaged.csv) results alongside the
replay in the main tables. The [replay](../ew-ww-current-madloop/current.py)
uses the known external squared masses when an invariant at the
scalar-integral boundary is within $10^{-9}$ GeV$^2$ of that mass
squared. The other channel invariants are spacelike or at least
$400^2$ GeV$^2$ and stay outside these windows. No loop numerator,
coupling or spin state is changed. We repeat the replay with a tenfold
increase of the mass window. The OneLOop tolerance stays at
$10^{-9}$ GeV$^2$ throughout.
The wider window gave identical results. For the model 1 electron,
the largest changes from native to replay were $4.72\times10^{-4}$
in the real finite part and $1.70\times10^{-4}$ in the imaginary
finite part, in units of the spin-averaged Born square. For the heavy
test lepton both changes stayed below $3.01\times10^{-13}$. The pole
coefficients were unchanged for both beams.

The [independent two-component calculation](../ew-ww-box-reference/README.md)
checks the same signed interferences. The largest absolute difference
of the complex finite parts in the main tables is below
$5.09\times10^{-13}$ for fixed spins and $1.16\times10^{-13}$ for
the averages in the same units. The largest corresponding differences
in the native tables are $5.02\times10^{-4}$ and $1.74\times10^{-4}$.

## Reproduction

Use [MadGraph5_aMC 3.8.1 and the electroweak UFO](../sm-loop-madloop/README.md).
Run from the repository root with absolute paths without spaces.
Use an empty directory separate from MadGraph.

```sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/ew-ww-box-madloop"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/ww-box.XXXXXX")
cd "$work"
python3 "$ref/box.py" "$MG5" "$UFO"
```

Use `--reuse` to rebuild the probes in generated projects or `--replay`
to recreate the four tables from the saved raw MadLoop results.
