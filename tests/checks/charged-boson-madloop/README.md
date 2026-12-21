# Virtual scattering into a charged vector pair

[The MadLoop driver](boson_pair.py) uses seven independent MG5_aMC
3.8.1 process exports. The final state is always $W^+W^-$, with $W^+$
at the specified scattering angle relative to the first beam. The
incident states are $AA,AZ,Ah,ZZ,Zh,hh,W^+W^-$. The real pole masses,
diagonal mixing and Thomson charge are those of model 1. All widths
are zero. We use $\mu=M_Z$ and three points in GeV,
$(\sqrt{s},\cos\theta)=(300,0.3),(500,-0.4),(800,0.27)$.

The [918 rows](helicity.csv) give the Born square and real and imaginary
parts of the single infrared pole and finite term of $2 B^*V$. We record
twice the helicities of the physical states. The [21 averages](averaged.csv)
sum final spins and average initial spins. We do not include real radiation
or a phase space factor. Each value uses the [quadruple CutTools
probe](../neutrino-boson-madloop/virtual.py), with the external shells
restored in the scalar integrals. The regularization is dimensional. We
retain the rational terms, all particle masses and all generations in
each export. No HEPCAT result enters the generation or the subtractions.

## Subtractions

The [bare and local columns](subtractions.csv) distinguish the MadLoop
calculation from the massive counterterms, which we evaluate independently
as in [the neutral elastic tests](../neutral-elastic-madloop/). The
external $W$ residue includes the derivative of the $W$ and photon bubble
at the charged pole. The mixed $A,Z$ coupling on an external leg varies
both the neutral vector and charged scalar vertices. In addition to
the shifts of all scalar masses, cubic couplings and charged couplings,
we include the tadpole in the charged scalar denominator. For
$W^+W^-\to W^+W^-$, use opposite charges in each exchange with the
external legs all incoming.

[The controls](checks.csv) compare every Born projection and every
single pole to a separate prediction, normalized by the spin-averaged
Born square. For charges $Q_i$ with incoming signs and signed momenta
$p_i$, put $\cosh\chi_{ij}=|p_i\cdot p_j|/M_W^2$. The pole of $2 B^*V$
divided by the Born square is

$$
 -\frac{e^2}{4\pi^2}
 \sum_{i<j} Q_i Q_j
 \left[(\chi_{ij}-i\pi\Theta(p_i\cdot p_j))\coth\chi_{ij}-1\right].
$$

The double pole vanishes because every external charge is massive.

## Absorptive parts

[The raw and projected columns](longitudinal.csv) retain both choices
for the imaginary part of the finite interference. They differ only
for a charged scalar exchange with an external photon or Z. Write
$w=M_W^2$, $z=M_Z^2$ and let $I_W,I_Z,I_{AZ}$ denote the imaginary parts
of the respective transverse self energies at the poles. The function
`vector_cuts()` computes these from the open fermion cuts using the
imaginary logarithm $+\pi$ between the two real parameter roots. There
are no adjustable coefficients.

For an external $V=A,Z$ the scalar coupling divided by the vector
coupling is $(M_V^2-w)/\sqrt w$. At the pole the longitudinal contraction
reproduces this ratio. When varying the parameters at fixed external
momenta, the longitudinal contraction holds $p_V^2-p_W^2$ fixed,
whereas the scalar coupling varies its numerator as well. Keeping
real pole counterterms in both representations therefore requires an
absorptive transfer to the longitudinal prescription on this part of
the Born amplitude. The external Z also mixes with the photon. Its half-field shift is
$-\Sigma_{AZ}(z)/z$. The change in the photon to Z coupling ratio
between the scalar and vector endpoints is $-1/(s_Wc_W)$.
Combining the two effects gives the fractional variation

$$
 i\frac{I_V-I_W}{M_V^2-w}
 +i\delta_{VZ}\frac{I_{AZ}}{z s_W c_W},\qquad I_A=0.
$$

The Higgs endpoint gives no such term. We check that the Born result,
infrared pole and real interference are unchanged under this transfer.

## Real-rate check

[The full comparison](longitudinal.csv) saves the Born square, all pole
coefficients and the full finite interference at each spin twice.
The raw columns use real pole counterterms in the linear gauge, with
no absorptive transfer. They include the ordinary real subtractions.
The subtraction tables separately retain the MadLoop terms before
those subtractions. The remaining columns use the longitudinal
prescription after the absorptive transfer.
[The replay test](../charged-boson-madloop/spincheck.py) requires
exact equality of the Born, pole and real finite columns for every
spin. [The summary](longitudinal-checks.csv) gives maximum absolute
changes at each point. The spin-summed real virtual rates therefore
do not depend on this imaginary-part prescription.

The local ZIP retains both the initial exploratory log and the final
replay. The initial log applied the vector mass terms before including
the Z mixing term. The final replay reads the same seven raw exports,
includes that mixing, and records both the unprojected and projected
interferences above.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/charged-boson.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/charged-boson-madloop/boson_pair.py" "$MG5" "$UFO"
~~~

Append `--reuse` to rebuild existing exports or `--replay` to read
the saved records. The local archive is
`tests/results/charged-boson-mg/charged-boson-madloop-raw.zip`.
A new calculation does not require any cache.
