# Electromagnetic W moments from spacelike MadLoop projections

[magnet_ww.py](magnet_ww.py) checks **two charge-normalized shifts**,
the magnetic dipole and electric quadrupole, using backward
$W^-e^-\to W^-e^-$ scattering. We take the [model 1](../../../models/vars1.mdl)
pole masses, diagonal mixing, zero widths and scales $M_Z,2M_Z$.
The electron supplies a conserved independent probe of the photon
vertex. The reference does not use HEPCAT amplitudes, static values or
Feynman integrals as inputs.

In a private [MadLoop](https://arxiv.org/abs/1103.0621) MG5_aMC 3.8.1
standalone, select loop attachments with one $\gamma$, one $W^-$
and one $W^+$. This includes the triangle and bubble topologies in
Feynman gauge, with all fermions, unphysical modes and local rational
terms. We check the 48 loops, 31 reduction groups and all 13 $R_2$
vertices. Project the four generated Born terms onto photon exchange
only, in both precisions. No contribution from the electron vertex,
vacuum insertions or boxes enters. We use the same private electroweak
UFO setup as the [massive decays](../charged-decay-madloop/), retaining
$R_2$ and omitting the stock UV counterterms. The original scan used
the equivalent private copy Portal.

The ratios cancel any term proportional to the Born amplitude,
including its phase, wave functions, neutral mixing and a common
charge shift. Consequently this test cannot determine the three
absolute form factors separately, fix the absorptive charge term,
or separate boson and fermion loops. It checks the two static
combinations of the total proper vertex. The nonzero-transfer
vertex in isolation is prescription dependent. These finite-transfer
ratios are intermediate data, not predictions for the scattering
cross section.

## Projections

In the pair center of mass let the incoming W move along $+z$ with
momentum magnitude $p$ and the outgoing W along $-z$. The electron
reverses as well. Put $\tau=p^2/M_W^2$ so that $q^2=-4M_W^2\tau$.
In each nonzero Born slot divide the complex interference $2B^*V$
by $2|B|^2$. We record the real part and repeat the projection with
a quarter-turn of the virtual amplitude before taking the real
part to obtain the imaginary component.

Take the averages $T,L,M$ of these ratios for TT, LL and TL.
Four transverse and two longitudinal electric slots flip the
electron helicity. Four magnetic slots preserve the electron
helicity and have one longitudinal and one transverse W. Averaging
parity partners removes the odd current. All other Born slots
must vanish. The mean Born squares obey

$$
 \frac{B^2_{LL}}{B^2_{TT}}=(1-2\tau)^2,\qquad
 \frac{B^2_{TL}}{B^2_{TT}}=8\tau^2 M_W^2/m_e^2.
$$

Using the [form-factor convention](../static-ww-reference/),
the electric ratios give $T=\delta F_1$ and
$(1-2\tau)L=(1+2\tau)\delta F_1-2\tau\delta F_2+
 2\tau(1+\tau)\delta F_3$. The magnetic ratio gives
$M=\delta F_2/2$. Hence the two columns of interest are

$$
 D=2(M-T),\qquad
 Q=\frac{(1-2\tau)(L-T)/(2\tau)-\tau D}{1+\tau}.
$$

They project $\delta F_2-2\delta F_1$ and
$2\delta F_1-\delta F_2+\delta F_3$. The [transfer table](transfers.csv)
retains each averaged Born square and complex ratio, the two
combinations and their single poles. The double poles vanish.
At finite transfer an isolated projected vertex can retain a
single pole. We test its static limit.

## Extrapolation and precision

For $\tau=2^{-j}$, $j=11,\ldots,30$, each three consecutive values
of $X=D,Q$ give an intercept
$X(4\tau)-4X(2\tau)+4X(\tau)$. This cancels both $\tau$ and
$\tau\log\tau$. [windows.csv](windows.csv) records all the intercepts.
For the dipole we average the last four, $j=27,\ldots,30$.
The quadrupole divides an electric difference by $\tau$. Its pole
test and variation across scales show loss of precision in the last
windows, so we average $j=21,\ldots,24$ for that moment. The
later windows are retained.

The [moment table](moments.csv) includes the maximum distance of
the reported mean from each of the four estimates, the preceding
estimate, and the linear intercept $2X(\tau)-X(2\tau)$ at the
last selected transfer. This is the window spread. We also give the
largest magnitude of the four single-pole intercepts and the
change between scales. The diagnostic is the largest of these
three numbers. It estimates numerical sensitivity without
assuming a confidence level or using a static benchmark.

All 2,880 spin calls and 80 sums at the two scales on the native
CutTools reduction with high-precision numerator reported status
120. We found no instability warnings. Each sum was compared with
the 36 spin entries using divisor six. At $M_Z$ the diagnostic is
$1.07\times10^{-11}$ for the dipole and $6.54\times10^{-10}$
for the quadrupole. The complex differences from the independent
[direct static integrals](../static-ww-reference/moments.csv)
are $5.07\times10^{-12}$ and $1.77\times10^{-10}$ respectively.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md),
Python with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/static-ww.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/static-ww-madloop/magnet_ww.py" "$MG5" "$UFO"
~~~

Use `--reuse` for the linked project or `--replay` to recompute
the projections from the four full scan logs. Their local archive is
`tests/results/static-ww-mg/static-ww-madloop-raw.zip`.
The two exploratory pilot logs are separate from the full grid.
