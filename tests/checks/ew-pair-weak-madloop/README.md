# Weak virtual correction to charged pair production

This validation compares HEPCAT with the interference of the one-loop
weak amplitude and the full neutral tree for
$e^-e^+\to t\bar t,b\bar b,\mu^-\mu^+$. MadLoop computes the loop
integrals and local rational terms in Feynman gauge. The
[separate Feynman calculation](../ew-pair-weak-reference/README.md)
supplies the on-shell counterterms. Neither stage reads HEPCAT amplitudes
or their numerical values. The only common inputs are physical model
parameters. The first calculation excludes both [closed fermion
loops](../ew-fermion-pair-madloop/README.md) and the
[virtual photon correction](../ew-photonic-madloop/README.md).
The second adds back the closed loops to obtain the full nonphotonic
real interference.

## Calculation

The driver makes two private copies of the MG5_aMC 3.8.1
`loop_qcd_qed_sm` model for the same `[virt=QED]` calculation.

1. The first uses the complete tree interactions without UV or local
   rational vertices. The loop filter removes photon and gluon lines
   **inside** the loop. It also removes loops containing only one or two
   lines with a fermion, which would contribute to the separate
   closed-fermion result. The four Born terms from photon, $Z$, neutral
   Goldstone and Higgs exchange are retained. The loop calculation
   includes the bosonic self energies, open-line vertices and boxes,
   including the required scalar and ghost terms.
2. The second adds the UFO's electroweak $R_2$ vertices for the neutral
   two-point functions and the external fermion couplings to these
   four exchanges. The driver copies their coupling definitions verbatim.
   MadLoop associates the rational vertices with the retained loops.

| Final pair | Loops | Local terms in the second run |
| --- | ---: | ---: |
| $t\bar t$ | 276 (+1) | 31 |
| $b\bar b$ | 276 (+1) | 30 |
| $\mu^-\mu^+$ | 218 (+1) | 22 |

MadLoop identifies one additional equivalent loop in each case. Its
multiplicity is retained. Each run checks the number of contributions
including the absence of UV vertices. The distributed UFO's external
counterterms assume massless light fermions in some places, as documented
in the [massive electron test](../ew-charged-pair-madloop/README.md).
The physical electron mass and its Yukawa coupling are nonzero here.

The native local fermion couplings include both weak and electromagnetic
terms. With $U_f=e^2 Q_f^2/(16\pi^2)$, the pure photon part on each
fermion pair multiplies the tree by $-2U_f$ for a vector coupling and
$-4U_f$ for a scalar or pseudoscalar. The driver subtracts this part using
the independent tree projection `qed_local`. The weak counterterms
include the photon contribution to the on-shell $W$ mass. This assignment
is distinct from a virtual photon attached to the external charged
fermions. The subtraction of closed fermions also applies to the
parameter shifts. No light quark Yukawa contribution from a closed
loop belongs in this block.

## Reading the tables

The original MadLoop results appear in `raw-averaged.csv` and
`raw-helicity.csv`. All channels use diagonal quark mixing, vanishing
widths, $\mu=M_Z$ and model 1 masses. The diagnostic channels `xt` and
`xb` set the incident mass and its Yukawa mass parameter to 35 GeV.
Energies are in GeV, and `costheta` is the cosine of the angle between
the incoming electron and the outgoing fermion. We use 400, 500 and
750 GeV with seven angles. We also record all 16 helicity assignments
at 500 GeV and 0.3, with labels twice the physical helicities in the order
electron, positron, fermion, antifermion.

The entries are $|B|^2$ and the coefficients of $2B^*V$, summed over
color. The averaged rows sum the spins and divide by four. The fixed
rows have no spin average. `cuttools` and `with_r2` give the real finite
part before and after including the local rational vertices. A second
Fortran executable projects the imaginary part in the run without
$R_2$. The local terms are real in this interference. The
[weak box driver](../ew-weak-box-madloop/README.md) also checks the
helicity sum, CutTools status, reversed reduction order and the change
under $\mu\to2\mu$. The latter adds $\log(4)$ times the single pole to
the unrenormalized finite real coefficient.

`assemble.py` combines the raw tables with `feynman.csv` and
`feynman-helicity.csv` from the independent calculation. In
`averaged.csv` and `helicity.csv` the finite real interference equals
`with_r2 - qed_local + ct_finite`. The single pole includes `ct_uv`.
The largest residual single pole divided by the spin-averaged Born
square is $8.37\times10^{-17}$ on the averaged grid. There is no
double pole.

For the top, the open $bW$ channel contributes an absorptive part to
the external on-shell shifts. The column `imaginary` retains MadLoop's
projection before any conversion. To compare two prescriptions which
each take the real part of the external shifts, use
`imaginary_matched = imaginary + absorptive_f - absorptive_u`.
The [external shift calculation](../ew-pair-weak-reference/README.md)
derives the conversion from the $bW$ discontinuity. It is zero in
bottom and muon production and leaves every real interference unchanged.
These checks concern virtual amplitudes with stable external states
in the zero-width approximation. They are not integrated cross sections.

## Restoring the closed fermions

`combined.csv` contains the sum of the real correction in `averaged.csv`
and the independently renormalized MadLoop closed-fermion result. The
top rows come from [neutral.csv](../ew-fermion-pair-madloop/neutral.csv).
For bottom and muon production, `sea.py` runs the same closed-fermion
model with the appropriate final masses, charges, isospins and colors.
It keeps the Yukawa couplings, includes all charged and neutral fermions
in the loops, and evaluates the derivative of the Born square with
respect to the on-shell inputs. The external masses and spinors are
held fixed when taking the derivative. Each run gives four Born terms,
145 (+194) loops and 57 local rational terms. The results including the
bare and counterterm parts are in `closed.csv`.

The combined result gives the following interferences at 500 GeV and
$\cos\theta=0.3$ with the ordinary model masses.

| Pair | $2\,\mathrm{Re}(B^* V)$ |
| --- | ---: |
| $t\bar t$ | 0.00230962540608 |
| $b\bar b$ | 0.000637215743240 |
| $\mu^-\mu^+$ | 0.00200581742057 |

The largest combined single pole relative to the Born square is
$8.61\times10^{-17}$ over the 105 samples. No soft or real radiation
term is included.

## Regeneration

Use the [MadLoop setup](../sm-loop-madloop/README.md), GNU Fortran,
Python 3.9 or later and absolute paths without spaces. From the repository
root run

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results
work=$(mktemp -d "$root/tests/results/pair-weak.XXXXXX")
cd "$work"
ref="$root/tests/checks/ew-pair-weak-madloop"
python3 "$ref/weak.py" "$MG5" "$UFO"
python3 "$ref/assemble.py"
python3 "$ref/sea.py"
```

The working directory contains the MadLoop projects, raw scan logs and
six CSV files. Use `--reuse` on the first and third commands to run the
existing projects again. To repeat only the on-shell subtraction in an empty
working directory, copy the two `raw-*.csv` tables there and run the
second command. Copy `closed.csv` there as well and run `sea.py` with
`--combine-only` to regenerate the combined table from those results.
The last digits can vary with the compiler.
