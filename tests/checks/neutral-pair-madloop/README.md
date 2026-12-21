# Neutrino annihilation through a neutral current

We compare the complete virtual electroweak correction, including the
photon, for $\nu_i\bar\nu_i\to f\bar f$ with a single neutral-current
Born exchange. We take the six quarks and the two charged leptons of
other families for each of the three neutrino beams. For distinct
neutrino pairs we use $e\to\mu$, $e\to\tau$ and $\mu\to\tau$ in
generation labels. Thus there are 27 channels. The charged-current
exchange for the charged lepton in the beam doublet and the crossed
identical-neutrino channels are outside this test.

Use real on-shell [model 1 masses](../../../models/vars1.mdl) in both
kinematics and Yukawa couplings, zero widths, diagonal quark mixing and
the Thomson charge. The beam neutrino moves along $+z$. The first
outgoing particle has positive $x$ and zero $y$ momentum. We evaluate
$(\sqrt{s},\cos\theta)=(500,0.4),(800,-0.27)$ at scales $M_Z$ and
$2M_Z$ in GeV. The [396 fixed spins](helicity.csv) are twice the
physical helicities in the stated order. Columns give the color sum
of the squared Born amplitude and the complex interference $2B^*V$
for the infrared single pole and finite part. The [108 spin
sums](averaged.csv) have only one physical incoming state.
The [raw subtractions](subtractions.csv) retain the individual
interference contributions described below.

## Independent generation

[portal.py](portal.py) runs [MadLoop](https://arxiv.org/abs/1103.0621)
in MG5_aMC 3.8.1 with the [electroweak UFO](../sm-loop-madloop/README.md)
in Feynman gauge. We retain every loop and rational term.
The standard UV terms assume massless light fermions. As in the
[massive W-pair check](../ew-ww-full-madloop/README.md), we remove those
UV terms only in a private model copy and calculate the massive
on-shell shifts independently. No HEPCAT amplitude or expected value
is an input to the generator.

With unit mixing a relabeling of generations is an exact permutation
of the model. The four exports have an electron neutrino beam and
produce a muon neutrino, muon, top or bottom pair. Both the mass
and Yukawa input move with each flavor. Quark generations are moved
as complete doublets. The charged partner of the incoming neutrino
is always included with its own mass, as is the distinct charged
partner of a neutrino in the final state. No charged fermion is
duplicated or omitted from the closed loops.

The program checks all 16 entries of the generated spin table per
point including inactive helicities. It compares the unpolarized call
to their sum divided by four, the divisor in the full UFO. We report
the sum over physical final spins for the unique active beam. As
in the [virtual gluon test](../pair-gluon-madloop/README.md) a
separate projection extracts the imaginary interference. For the
[main tables](helicity.csv), the scalar integrals use on-shell
invariants restored from the known masses. The
[native spins](native-helicity.csv) and [native sums](native-averaged.csv)
use unmodified CutTools inputs with the same massive counterterms.

## Subtractions and checks

Let $z=M_Z^2$, $D_a=\delta a/a$, and $L_f,R_f$ denote the external
residue shifts. We use the [bosonic](../ew-reference/README.md)
and [fermionic](../ew-fermion-pair-madloop/subtraction.py)
contributions to $\delta e$, $\delta M_W^2$ and $\delta z$.
Use the charged [external shifts](../charged-decay-madloop/decay_shifts.py)
with both massive photon and weak contributions, and the
[neutrino residues](../neutral-massive-madloop/shifts_neutrino.py).
Only the two neutrino ends of a given line contribute $L_{\nu}$.
The two external square roots give one full residue shift together.

For a final charged fermion define $a=T_3-Qs_W^2$,
$b=-Qs_W^2$, $\beta=\sqrt{1-4m_f^2/s}$. If the outgoing helicities
match set $x=y=1$. Otherwise take $x=1-h_3\beta$, $y=1+h_3\beta$
with doubled helicity $h_3$. The fractional Born variation is

$$
2(D_e-D_{s_W}-D_{c_W}) + L_{\nu_i}
+ \frac{\delta z}{s-z}
+ \frac{x(aL_f-Q\delta s_W^2)+y(bR_f-Q\delta s_W^2)}{xa+yb}.
$$

For final neutrinos the last fraction reduces to $L_{\nu_j}$.
Internal field renormalizations cancel between the vertices and
propagator. This variation gives the two real interference columns
`ct_pole` and `ct_re` after multiplication by twice the Born square.
Add them to `bare_pole` and `bare_re`. The imaginary pole is unchanged.

For an open charged-current threshold the two real-residue conventions
differ in their absorptive part. We add to `bare_im` the `phase`
column

$$
2|B|^2\frac{xa}{xa+yb}
\operatorname{Im}\bigl(\delta Z^F_L-\delta Z^U_L\bigr).
$$

This is the [analytic difference of the two external residue
cuts](../charged-decay-madloop/residues.md) on both ends of the
outgoing line. Only the top has this cut. The original interference
remains available. There is no fit of an imaginary part.

The driver checks the double pole, massive soft single pole, spin
sum and scale dependence. Doubling the scale shifts the finite term
by the single pole times $\log 4$ to within $6.13\times10^{-16}$
of the corresponding spin-summed Born square. Compared with the
[independent two-component reference](../neutral-pair-reference/reference.csv)
after forming the interference, the largest absolute difference
over the 396 spin slots in those units is below $2.06\times10^{-14}$
for the matched inputs and $2.04\times10^{-6}$ for native inputs.
This checks virtual matrix elements only.

## Reproduction

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md) and
Python with mpmath. Set MG5 and UFO to absolute paths and start from
the repository root.

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/neutral-pair.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/neutral-pair-madloop/portal.py" "$MG5" "$UFO"
~~~

Use `--reuse` to repeat the scans from compiled projects or
`--replay` to recompute the tables from the 216 saved logs.
The local archive is
`tests/results/neutral-pair-mg/neutral-pair-madloop-raw.zip`.
Regeneration does not depend on this cache.
