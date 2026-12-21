# Neutral bosons to charged fermions in MadLoop

This set treats $AA,AZ,Ah,ZZ,Zh,hh$ scattering into each of the nine
massive charged fermion pairs of [model 1](../../../models/vars1.mdl).
The three points are $(\sqrt{s},\cos\theta)=(300,0.3),(500,-0.4)$
and $(800,0.27)$ in GeV. For the top we replace 300 by 400 to keep the
pair above threshold. We use $\mu=M_Z$, zero widths, pole masses in
both kinematics and Yukawa couplings, diagonal mixing, $g_s=1.117$ and
the Thomson charge. The first particle travels along positive z. The
outgoing fermion moves towards positive x in the scattering plane.

[charged_final.py](charged_final.py) uses the same [independent virtual
probe](../neutrino-boson-madloop/virtual.py) as the neutrino-pair
calculation. We generate each process in MG5_aMC 3.8.1 with a charged
lepton, up or down pair as appropriate. Complete generation
permutations retain the actual partner masses and all closed loops.
For example, the command
`generate a z > t t~ QED=2 QCD=0 [virt=QED QCD]`
returns both corrections separately for each spin. The [physical
pole shifts](../neutrino-boson-madloop/pair_terms.py) and generated
Born projection are independent. No HEPCAT amplitude or target value
is used as input.

The [2,700 EW](ew-helicity.csv) and [1,800 QCD](qcd-helicity.csv)
rows use twice the physical helicities. Each gives the final color
sum of $|B|^2$ and both real and imaginary parts of $2 B^* V$, grouped
by single infrared pole and finite term. The [162 EW averages](ew-averaged.csv)
and [108 QCD averages](qcd-averaged.csv) sum final spins and divide
by the number of initial spin states. These are virtual corrections.
They omit real radiation and phase space factors.

## Local terms

We use the private [massive-fermion UFO copy](../charged-decay-madloop/decays.py)
with its original rational terms. It was named Portal during generation
and is named FullDecays in the driver. We supply the massive on-shell
subtractions separately from the generated loops. The probe uses
quadruple CutTools integrands with external shells restored in scalar
integrals and [both interference projections](../quark-pair-madloop/capture.py).
The [EW](ew-subtractions.csv) and [QCD](qcd-subtractions.csv)
subtraction tables retain the bare interference and local contributions.

For each of the two orders of the incoming fields along the fermion
line we vary the two endpoint couplings, the mass term between them
and the denominator. In particular, for internal invariant $k^2$ the
denominator contributes $2m\,\delta m/(k^2-m^2)$ as a fractional
variation. External spinors are held fixed. Each leg of chirality $a$
contributes $\delta Z_a/2$. The neutral vector couplings are $eQ$
and $G A_a$ where $G=e/(s_W c_W)$, $A_L=T_3-Qs_W^2$ and $A_R=-Qs_W^2$.
The external mixing terms add the other neutral coupling multiplied
by half the corresponding field transition. The Higgs coupling $m/v$
has fractional variation $\delta m/m-\delta v/v$. For annihilation
through the Higgs or Z we vary the associated masses and couplings
including the tadpole contribution to the cubic scalar coupling.
These rules naturally cover the massless neutrino limit as well.

The [EW checks](ew-checks.csv) and [QCD checks](qcd-checks.csv)
compare the tree projections and the soft coefficient of each spin
to independent predictions. For $\cosh\chi=s/(2m^2)-1$ that coefficient
in the interference, divided by the Born square, is

$$
\frac{g^2}{4\pi^2}\left[(\chi-i\pi)\coth\chi-1\right]
$$

with $g^2=e^2Q^2$ for EW and $g^2=4g_s^2/3$ for QCD. There is no
double pole because the charged particles are massive.

## Top phase conventions

The [top diagnostic](top.csv) changes only the imaginary part of the
finite EW interference. The linear-gauge raw column retains real
mass and residue shifts. The complex column restores all absorptive
parts of the weak top mass and residues, including the mass on the
internal line and every corresponding Yukawa coupling. The remaining
two columns use real pole shifts for two specified prescriptions.

Write $M=\operatorname{Im}(\delta m/m)$ and
$L_X,R_X=\operatorname{Im}(\delta Z_{L,R}^X)$ on the open $Wb$ cut.
The physical spin prescription transfers $i(L_F-L_U)/2$ per left
external leg. The right difference vanishes. For Zh the scalar endpoint
in the linear gauge uses the mean field residue and the Yukawa
coupling. Its longitudinal counterpart uses the chiral weights of
the Z current. This gives an additional imaginary fractional shift

$$
 i\left[M+\frac{A_L+A_R}{A_L-A_R}\frac{R_X-L_X}{2}\right].
$$

Use $X=U$ together with the left-leg transfer for the physical column.
Use $X=F$ without that transfer for the linear column when comparing
with the [background-field reference](../neutral-charged-reference/).
All shifts come from the independent on-shell self energies. No data
are adjusted by matching a measured discrepancy.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/neutral-charged.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/neutral-charged-madloop/charged_final.py" "$MG5" "$UFO"
~~~

Append `--reuse` to rebuild existing exports or `--replay` to read
the saved records. The local archive is
`tests/results/neutral-charged-mg/neutral-charged-madloop-raw.zip`.
A new calculation does not require any cache.
