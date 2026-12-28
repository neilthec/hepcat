# Integrating HEPCAT one-loop weights with CalcHEP and MadEvent

The two numerical programs provide the phase space, flux and integration.
HEPCAT supplies the squared amplitude. The two integrations test the
interfaces and their normalizations. An independent amplitude comparison
requires a separate calculation such as MadLoop.

Run the commands from the HEPCAT root. Set `CH` to the compiled CalcHEP
3.9.2 directory and `MG` to the root of MadGraph5_aMC 3.8.1. These versions
were tested. Each command takes a new output directory. The original
installations are left unchanged. Use just one host by specifying only
its corresponding option.

## From a model-1 particle list

Use a HEPCAT build with `HEPCAT_SM_PAIR=ON`, `HEPCAT_QED_NLO=ON` and
the matching COLLIER library. Set `b` to this build directory, `SP` to
the SPINAS source root, and `CH` and `MG` as above. Run from the repository
root. For a quick example, ask for gluons and an electron pair in any
all-incoming order.

```sh
d=examples/results/loop-gg-ee
"$b/hepcat-loop" models e G G E --spinas "$d"
cat "$d/integration.json"
python3 "$d/run_hosts.py" --build "$b" --spinas "$SP" --calchep "$CH" --madgraph "$MG" \
  --points 1200 --iterations 5
cat "$d/integration/rates.tsv"
```

The same files are written by
`construct_one_loop({"e","G","G","E"}, sm).write_spinas(d)`.
The default physical crossing is **G G to e E**, even when the first input
label is `e`. Read the ordered legs, pole masses and observable from
`integration.json`. To use another energy, cut or random seed, give
`--roots` in GeV, `--cut` and `--seed`, together with a new `--output`
directory. Each run saves the actual settings in `inputs.json`. The
launcher uses the same model directory as the checkout by default.
Use `--models` for another copy. The compiled callback checks the masses
and couplings against the export.

The launcher builds the exported SPINAS project, compiles `n_calchep` and
a MadEvent survey worker, and integrates the same matrix element in both.
Specifying one installation runs only that program. For a Monte Carlo run, omitting both uses
`../CalcHEP/calchep_3.9.2` and `../MadGraph`. SPINAS defaults to
`../spinas`. If the HEPCAT source tree moves, regenerate the export or
set `HEPCAT_SM_HOST_ROOT` to its `csource/sm_loop_hosts` directory.

For scattering the auxiliary scalar labels specify the phase-space masses.
The MadEvent worker calls the SPINAS provider in place of its matrix
element. The single channel needs neither color flow sampling nor
helicity recycling. CalcHEP calls the same provider. The callback reconstructs
the angle in the partonic center-of-mass frame from the host momenta,
sums physical spins and colors, averages the incident states and divides
by two for identical daughters. The hosts integrate the labeled phase
space. A survey reports the number of evaluations the host actually used.
MadEvent can increase it between iterations. Use these outputs for integrated
rates, not event generation.

### Deterministic angular integration

With fixed incident energy and two particles in the final state, the
unpolarized rate depends on only one angle. For a finite loop square or
a finite Born term plus its virtual interference, use `--angular` to
integrate the compiled SPINAS weight directly. For example, for two
gluons going to two photons at 500 GeV, run

```sh
d=examples/results/loop-gg-aa
"$b/hepcat-loop" models G G A A --spinas "$d"
python3 "$d/run_hosts.py" --build "$b" --spinas "$SP" --angular --roots 500 --cut 0.8
cat "$d/integration/angular.json"
```

This command needs neither Monte Carlo installation. For a comparison,
add `--calchep "$CH" --madgraph "$MG"` and use a fresh `--output` directory.
The requested surveys write their usual `rates.tsv` separately. The angular
calculation also respects `--physical-order` when the export supports that
crossing. In every case, check the beam ordering and masses in `inputs.json`.

For an angular cut $|z|<c$ with $z=\cos\theta$, HEPCAT computes

$$
\sigma = \frac{|\mathbf p_{\rm out}|}{32\pi s |\mathbf p_{\rm in}|}
\int_{-c}^{c} dz\, w(z).
$$

The momentum magnitudes are evaluated in the center-of-mass frame with
the actual four masses. The event weight $w$ already contains the initial
spin and color averages and the final-state symmetry factor. The result is
reported in pb. The example gives approximately 0.00039172477 pb with
model 1. This checks the integration of the same amplitude. Comparing
the result with a separate MadLoop calculation checks the amplitude too.

Gauss-Legendre integration starts at `--angular-order 8` and doubles the
order up to `--angular-max-order 128`. It stops when two successive grids
sample a nonzero contribution and the absolute change is at most the larger
of `--angular-atol-pb` (default zero) and `--angular-rtol` (default
$10^{-6}$) times the magnitude of the latest rate. For a signed rate close
to zero, choose a meaningful absolute tolerance in pb. The report records
each order, the total number of calls and the final change. This change
measures convergence. It supplies neither a Monte Carlo uncertainty nor
a guaranteed error bound. Increase the order to check a sharply peaked
integrand. An unresolved run saves its history with `converged: false`
and exits with a failure status.

Use the Monte Carlo options for observables requiring additional radiation,
jet measurements or subtraction. A two-body angular integral alone would
omit contributions. The angular option requires fixed energy, zero widths,
no PDFs and a cut strictly between zero and one.

### Choosing the beams of a finite two-body process

Give `--physical-order` **physical** labels, with the two incoming
particles first. For the example above, integrate electron-positron
annihilation to two gluons with

```sh
python3 "$d/run_hosts.py" --build "$b" --spinas "$SP" --calchep "$CH" --madgraph "$MG" \
  --physical-order e E G G --output "$d/annihilation" --roots 500 --cut 0.8
cat "$d/annihilation/rates.tsv"
```

The input to `hepcat-loop` still uses all-incoming labels.
`integration.json` records the default crossing of the project.
The run's `inputs.json` records the physical order, masses and any
transformation used. The cut applies to the cosine of the angle between
beam 1 and daughter 1 in the center-of-mass frame. An independent
native loop-induced survey requested with `--native-ufo` generates the
requested physical process.

For fixed incident particles the exporter sets the PDF labels to
`none` in both the active and default MadEvent cards of the generated
process. For example, a pair of incident $W$ bosons can otherwise inherit
the effective vector boson approximation (EVA) from the default card.
Even with both `lpp` entries zero, this changes the weights of the spin
states. The comparison checks the compiled labels, beam energies and
polarizations before accepting the native rate.

For a model-1 neutrino beam the only physical incident helicity is
left-handed. For an antineutrino it is right-handed. The native run card
uses `polbeam1` or `polbeam2` at -100 or +100 respectively. These values
are recorded in `native/inputs.json`. A standalone unpolarized MadLoop
call can average over an extra, inactive helicity for each neutrino
beam. Use the active helicities when comparing individual points.
The native MadEvent survey already includes that beam selection.

For a finite, unpolarized two-body rate one can swap a pair of beams
or daughters. Each swap reverses the cosine. CPT also allows the inverse
process with all charges conjugated. In that case the spin and color
sum is unchanged at the corresponding angle. HEPCAT removes the old
beam average and applies the new one. In this example those state counts
are $16^2$ and $2^2$. The identical gluons require a factor $1/2$.
The new event weight is therefore 32 times the original at corresponding
angles. Each host evaluates the phase space and flux for the new masses.

The same `G G e E` export accepts `--physical-order G e G e` or
`--physical-order G E G E`. These are elastic processes. The triangle
invariant is $t=-2k^2(1-\cos\theta_g)$, with $k=(s-m_e^2)/(2\sqrt{s})$
and $\theta_g$ the angle between the gluons. The host recomputes the
scalar and axial moments for spacelike $t$ and averages over the
32 incident spin and color states. The formula for the spin-summed
and averaged square uses `LoopT` in `formulas/e.elastic_squared.wl`
and its LaTeX counterpart. The same prescription applies to the
other charged-lepton flavors.

The native loop-induced surveys use MadLoop's automatic stability
checks and rescue by default. When that leaves exceptional calls, use
`--native-ufo "$UFO" --precision quadruple` for a separate fixed-precision
survey. This switch applies only to the independent MadLoop integration.
It disables MadLoop's comparison between reduction orderings. Keep the
stability log and compare with separate angular samples.

For instance, the `ne Ne nm Nm` export accepts both
`--physical-order ne nm ne nm` and `--physical-order ne Nm ne Nm`.
These two amplitudes require different orientations of the second
neutrino current. HEPCAT contracts the external spinors at the physical
spacelike transfers. For `--physical-order ne ne ne ne` use the
`ne Ne ne Ne` export. The two assignments of the daughters enter
with the relative Fermi sign before taking the interference. Only the
final rate includes the factor $1/2$. Symbolic Born and one-loop
expressions in the SPINAS project's `scattering/` directory use
`like` for two neutrinos or two antineutrinos, and `unlike` for a
neutrino and an antineutrino of different flavors. The canonical
annihilation expressions are unchanged.

For gluon scattering on a boson, begin with the two-gluon fusion
export. For example, use `G G Z h` and choose `--physical-order G Z G h`
or `--physical-order G h G Z` when running the hosts. For `G G W+ W-`
choose `--physical-order G W+ G W+` or `--physical-order G W- G W-`.
The gluons now carry spacelike transfer. For $G X \to G Y$ it is
$t=-(s-m_X^2)(s-m_Y^2)(1-\cos\theta_g)/(2s)$.
The four-link spinor products and the scalar and axial terms are
evaluated in this region. The two gluons carry a common adjoint index.
Summing over the final color cancels the average over the initial color.
The incident spin divisor is $2(2J_X+1)$ for a massive boson and 4 for
a photon. Each host prepares the symbolic polarization amplitudes once
per channel and recomputes the tensor integrals at each point.
For a symbolic projection with a longitudinal incoming Z, run

```sh
cmake --build "$b" --target hepcat-loop-formulas
"$b/hepcat-loop-formulas" models sm gluonfusion.GZGh.xLyh.loop mathematica
```

Here the spin labels follow the physical order $G,Z,G,h$. Replace
`mathematica` by `latex` for the same projection in LaTeX.

A single exchange between an incoming and an outgoing particle generally
changes the physical region of the loop integrals. For a loop-induced
channel made entirely of photons, Z bosons and Higgs bosons,
HEPCAT can sew directly in that region. For example, an export of
`A A h h` accepts `--physical-order A h A h`. The same option works
for `Z Z h h` with `--physical-order Z h Z h`. In the latter example
HEPCAT evaluates the Born term, the loop and its counterterms with
a Z boson on each side. It averages over the three initial Z spin
states, with no identical-particle divisor. The channel opens at
$m_Z+m_h$. Other single exchanges
are rejected when no suitable provider is available.
This option excludes decays and rates requiring real radiation or
subtraction. The same restriction applies to an explicit request for
their default order. Omit the flag to run them in the supported order.

### Reusing neutral scattering expressions

For repeated evaluations of a single four-boson reaction the generated
CalcHEP and MadEvent callbacks prepare the symbolic spin coefficients
once, in the requested physical order. Tensor integrals are evaluated
again at each new point. To use the same interface directly in C++,
keep the elementary model alive and prepare one channel per process.

```cpp
const neutral_boson_project::channel channel(sm,"AAZh");
const neutral_boson_project::process p(channel,500.L,0.3L);
auto average = p.amp2();
```

For a reaction with a Born term use `neutral_elastic_project`, for
example with `"ZZhh"`, and read `p.average()` for the Born contribution
and interference. Use the constructor taking `sm,key,energy,cosine`
to evaluate a single point with only one symbolic spin projection in
memory at a time. Keep the library and exported headers together.

### Matching the observable

* Use fixed-energy partonic beams, no PDFs, zero widths, diagonal quark
  mixing and the supplied pole masses. The reference scale is the model
  Z mass. For a separate MadLoop run, use a UFO with the same nonzero
  charged masses, couplings, scale and renormalization prescription.
  A standard massless light-flavor approximation changes the calculation.
* A two-body scattering defaults to 500 GeV and
  \(|\cos\theta|<0.8\), where \(\theta\) is the angle of leg 3 relative
  to leg 1. One cut in the SPINAS callback applies to both hosts.
  For independent MadGraph integration remove extra jet, photon and lepton
  cuts. At fixed two-body energy the equivalent requirement on either
  daughter is \(p_T>0.6\,|\mathbf{p}_3|\) in the center-of-mass frame.
* For a distinct charged-lepton pair annihilating to a different charged
  fermion pair use **all angles** and \(M_{f\bar f}>400\) GeV at 500 GeV.
  Set `--min-pair-mass` to change the cut. The real photon integral rejects
  a mass range containing an open, zero-width Z or Higgs pole. For quark
  pairs the cut is on the two quarks alone, without the photon or gluon.
  This is a massive, bare-pair observable. Its fixed-order corrections
  can be large when the quark masses are small.
* For neutral-current production of a massive charged pair from neutrino
  beams integrate over all photon energies and all angles. The final state
  can be a quark pair or a different generation of charged leptons.
  Equal-generation charged leptons have an additional charged-current
  exchange. The single-current formula does not apply to that case.
* Decays use the full two-body phase space with no cuts. For inclusive
  decays the real radiation is already integrated. Do not impose cuts on
  its unresolved momentum.

For both kinds of lepton beams the inclusive quark rate includes the
electroweak and QCD corrections by default. Use `--ew-only` on the
exported `run_hosts.py` for the original electroweak calculation.
The virtual gluon contribution comes from the quark-pair SPINAS client.
Only the final quarks can emit a gluon. For a color singlet pair the
gluon square follows from the final-state photon square by multiplying
by \(C_F\alpha_s/(Q_q^2\alpha)\). HEPCAT determines this ratio from
the sewn couplings. The implementation checks the Born normalization
and each pole cancellation independently. The two surveys in
`components.tsv` are nonnegative. Their difference gives the signed
NLO result, including the Born term once.

For the charged-beam inclusive rate let \(B(z)\) be the Born square,
\(V(z)\) the finite virtual interference, \(\sigma_B\) the integrated
Born rate and \(R\) the finite subtracted real rate with the same mass cut.
The hosts integrate \(B(z)+V(z)+B(z)R/\sigma_B\). The integral of the last
term is exactly \(R\) for the full angular range. The real photon phase space
is integrated by HEPCAT using order 48 quadrature. The callback checks
the cancellation of the virtual pole against the local soft coefficient
at each sampled angle. Only the total is meaningful for this projection.
The reported sampling uncertainty excludes the separate real quadrature.

### Neutrino annihilation through a single neutral current

~~~sh
d=examples/results/loop-nu-muons
"$b/hepcat-loop" models ne Ne m M --spinas "$d"
python3 "$d/run_hosts.py" --build "$b" --spinas "$SP" --calchep "$CH" --madgraph "$MG" \
    --points 25 --iterations 3
cmake --build "$b" --target test_sm_neutral_inclusive
"$b/test_sm_neutral_inclusive" models 48
~~~

With no angular cuts, the spin density of the final state after integrating
all orientations is proportional to the identity on the three spin states
of the neutral current. This holds for the Born pair and for the pair plus
a photon after subtraction. The ratio of their integrals is independent
of the polarization produced by the incident neutrinos. The callback
evaluates this ratio at the actual invariant mass, multiplies it by the
Born distribution and adds the full virtual interference at each angle.
The angular integral is a total rate. The distribution is not a prediction
for an angular or photon spectrum. No QCD correction is included.

The test integrates the weak part separately and checks that the photon
correction agrees with the inclusive decay result at the same invariant.
It also varies the soft cutoff and checks the infrared pole point by point.
At 500 GeV for electron neutrinos to muons, the two host surveys gave
0.44452 ± 0.00185 and 0.44942 ± 0.00698 pb. Changing the angular quadrature
from 32 to 48 and 64 nodes gave 0.44527138, 0.44527154 and 0.44527156 pb. The
[MadLoop checks](../../tests/checks/neutral-pair-madloop/README.md)
are separate comparisons of virtual terms.

### Available observables

The constructor records an unavailable status with a reason when a finite
rate cannot be supplied. No two-point insertion defines a separate rate.
The model-1 export provides the following integration paths. These are counts
of distinct families in the constructor's crossing. They do not count
independent Monte Carlo comparisons. The 325 exports include 34 decays and 291 scattering families.
For the 49 two-body scatterings without a separate radiation integral, we
compared one accepted weight per process with the independent references.
The maximum relative difference was 7.22e-13. This checks the spin average
and the identical-particle factor at that angle. See the
[full test procedure](../../tests/SM-1-loop-inventory/README.md#check-the-particle-list-constructor).

| Families | Observable |
|---:|---|
| 3 | Leading radiative Higgs widths to AA, ZA and GG |
| 3 | Z to a neutrino pair including the weak correction |
| 28 | Open massive-current decays of Z, W, Higgs, top and antitop including EW and applicable QCD corrections |
| 34 | Nonzero loop-induced two-body scattering, including 10 neutral boson, 6 gluon fusion to two bosons, 3 gluon current, 3 gluon fusion to charged leptons and 12 neutrino channels |
| 15 | Born plus finite virtual interference for ZZ to ZZ or hh, hh to hh, ZZ or Zh to neutrinos, and scattering of neutrino pairs |
| 24 | Inclusive EW production of a massive charged pair through a single neutral current from neutrino beams |
| 21 | Inclusive EW production of a different charged fermion pair from charged-lepton beams |
| 109 | Two electroweak bosons producing a massive charged pair or two charged bosons, with a radiation veto |
| 57 | Four fermions with radiating charged or colored legs, with a radiation veto |
| 30 | Gluon beams producing quarks, with a radiation veto and incident collinear subtraction |
| 1 | Four-gluon partonic coefficient with at least two gluon jets above the cut |

The vanishing one-adjoint channels, three gluon-fusion neutrino pairs and
the charge-reversal zeros AAAh, Ahhh and GGAh receive no survey.

### Adding real radiation

~~~sh
d=examples/results/loop-aa-muons
"$b/hepcat-loop" models A A m M --spinas "$d"
python3 "$d/run_hosts.py" --build "$b" --spinas "$SP" --calchep "$CH" --madgraph "$MG" \
  --points 200 --iterations 4 --radiation-samples 128 --radiation-fraction 0.04
~~~

Here a photon with energy below 10 GeV at 500 GeV is included. The cut
is on twice the energy divided by the beam center-of-mass energy. Apply
the angular cut to the tagged pair in its rest frame, with axes obtained
by a rotation-free boost. The photon or gluon amplitude is sewn from model
1 and saved with the generated SPINAS code. At each projected angle the
provider checks pole cancellation, adds the integrated soft contribution
and samples the exact real spin sum minus the local subtraction. The
sample count is per radiator. Increase it together with the host survey
size and check convergence with independent seeds.

### Fermion annihilation into electroweak bosons

Run the same two-photon project with muon beams by changing the
physical order. Keep the output directories separate.

~~~sh
python3 "$d/run_hosts.py" --build "$b" --spinas "$SP" --calchep "$CH" --madgraph "$MG" \
  --physical-order m M A A --output "$d/annihilation" --roots 500 --cut .8 \
  --radiation-fraction .04 --points 200 --iterations 4 --radiation-samples 128
~~~

This option also accepts the inverses of the other model-1 electroweak
boson pairs producing two fermions. For example, a project with beams
W- and A producing Ne and e accepts `ne E W+ A`. The 102 reactions
comprise 54 neutral-boson pairs, 36 with one W and 12 with two W bosons.
They are extra physical orderings of the same families in the table.

CPT relates the unpolarized Born and virtual coefficients at the
corresponding two-body angle. The host changes the spin and color
averages, flux and identical-particle divisor. It sews the radiative
amplitudes for the requested beams and evaluates the soft subtraction
in that frame. For two photons in the Born process we integrate over
two hard photon slots and one soft slot with a single divisor of two
for the hard pair. The veto must lie below the least possible hard
photon energy throughout the recoil interval.

With `--native-ufo "$UFO"` the comparison uses a MadLoop grid for the
boson beams with a separate CPT transformation, and fresh MadGraph
real amplitudes for the requested fermion beams. The grid before
crossing is in `native/source-virtual.csv`. This comparison shares the
two-body crossing assumption. A [separate MadFKS driver](../../tests/SM-1-loop-inventory/scattering/annihilation.md)
generates the inverse physical process directly.

### Elastic neutrino scattering

For $\nu_e\mu^+\to\nu_e\mu^+$ keep the neutrino first in both
the initial and final state. The constructor arguments use the
all-ingoing labels. From the repository root run

~~~sh
b="$PWD/tests/results/sm-ir"
d="$PWD/tests/results/neutrino-muon"
"$b/hepcat-loop" models ne M Ne m --require-crossing --list --spinas "$d"
python3 -B "$d/run_hosts.py" --build "$b" --models models --spinas "$SPINAS" \
    --calchep "$CH" --madgraph "$MG" --native-ufo "$UFO" \
    --points 64 --iterations 3 --seed 7813 --radiation-samples 16 \
    --reference-points 32 --reference-samples 256
~~~

This is a small integration check. Increase the statistics to measure
a rate. `--reference-points` sets the even number of independent
MadLoop angles. `--reference-samples` sets the number of real MadGraph
events per angle. Use `--reference-seed` and `--reference-real-seed`
to vary the two draws. The comparison uses the model-1 masses, couplings
and scale with zero widths and the same energy veto and angular cut
for all three surveys. The reference stratifies the inverse transfer
$1/(M^2-t)$ with $M=M_Z$ for neutrino beams and $M=0$ for charged
beams. With identical fermions the two half intervals resolve the
forward and backward enhancements separately. The Jacobian enters
only the integral, leaving each fixed-angle test unchanged.

The [virtual reference](../../tests/SM-1-loop-inventory/scattering/nu-transfer/)
regenerates the requested crossing with a single physical neutrino
helicity. The charged partner has an additional charged-current
contribution. For [two massive lines](../../tests/SM-1-loop-inventory/scattering/charged-transfer/)
use the same flags and put the charged lepton first. For a quark or
antiquark the color correlation joins
legs 2 and 4. The QCD and electroweak virtual terms share one Born
contribution. `integration/native/points.tsv` records the checks of
the SPINAS callback at the virtual and real points. This independent
matrix-element test uses the veto subtraction. The separate
[MadFKS runs](../../tests/SM-1-loop-inventory/scattering/nu-fks/)
also test the integration and subtraction independently.

### Charged-current transfer

For $\nu_e \mu^-\to e^- \nu_\mu$ use the same survey command after

~~~sh
d="$PWD/tests/results/charged-transfer"
"$b/hepcat-loop" models ne m E Nm --require-crossing --list --spinas "$d"
~~~

The [weak transfer check](../../tests/SM-1-loop-inventory/scattering/weak-transfer/)
generates the requested beam order independently. Each line changes
member within its doublet. The angular sampling uses $1/(M_W^2-t)$
with the actual four masses. In $\nu_e b\to e^-t$ the color singlet
joins legs 2 and 4. With two quark lines the second singlet joins
legs 1 and 3. The comparison retains the separate EW and QCD poles,
the common Born weight and the physical incoming spin and color average.

### Elastic quark transfer and Compton scattering

Reuse the survey command above after creating either of these projects.
The first two particle names select the beams. All four names in the
constructor are incoming.

~~~sh
d="$PWD/tests/results/quark-transfer-uc"
"$b/hepcat-loop" models u c U C --require-crossing --list --spinas "$d"
~~~

For $u c\to u c$ the [independent MadLoop sampler](../../tests/SM-1-loop-inventory/scattering/quark-transfer/virtual.py)
keeps both color structures and all four interference orders. Each
of the six color correlations is evaluated from the independent Born
currents. The check includes the exchange term for identical quarks
and the additional charged current for weak partners. The divisor for
two identical final particles enters once in the phase space.

~~~sh
d="$PWD/tests/results/compton-Ae"
"$b/hepcat-loop" models A e A E --require-crossing --list --spinas "$d"
~~~

For $\gamma e^-\to\gamma e^-$ specify the boson first in each pair.
The [neutral Compton sampler](../../tests/SM-1-loop-inventory/scattering/compton/)
accepts both fermion charges and any ordered pair of $\gamma,Z,h$.
It samples $1/(m_f^2-u)$ and includes the angular Jacobian in the
integral. The two tagged particles and the extra photon are labeled.
The energy veto distinguishes the extra photon. For a quark the
color correlation runs from leg 2 to leg 4.

For a [charged-vector transfer](../../tests/SM-1-loop-inventory/scattering/compton-w/)
use the same flags. For example $W^+e^-\to\gamma\nu_e$ has inputs

~~~sh
d="$PWD/tests/results/compton-We"
"$b/hepcat-loop" models W+ e A Ne --require-crossing --list --spinas "$d"
~~~

Its inverse has inputs `A ne W- E`. The independent sampler uses
uniform angular strata with a separate spin average for each beam.
For a quark and its weak partner both masses enter the kinematics.

In each case `--native-ufo` uses the generated physical order,
the supplied energy and cuts and the model-1 pole inputs. The optional
MadGraph comparison tests the virtual and real matrix elements at
individual points and integrates them using the same veto prescription.
A separate native MadFKS run also tests the subtraction.

### Checking transfers after radiation

With zero widths a cut on the two-body angle does not by itself exclude
an exchange pole after recoil. For example, in `W+ h -> t B` at 300 GeV
the bottom pole is at `cos(theta) = 0.80987` before emission. Radiation
opposite the W with `2 E / sqrt(s) = 0.038` moves the pole to 0.79744,
inside the cut of 0.8. This is a physical pole. The host checks both
beam directions and both tagged legs over the entire allowed recoil
interval before building the project. Its bound is conservative. If it
cannot exclude a pole, reduce `--cut` or `--radiation-fraction`, or
change `--roots`. At 300 GeV a cut of 0.5 works for this example.

For fixed-energy radiation vetoes and jet rates, both hosts now use
`--map-cut` by default for the two-body integral. They sample only the
accepted angular interval. The integration variable \(x\) still runs from \(-1\) to \(1\).
The host evaluates at \(z=cx\) and multiplies the integrand by \(c\),
where \(c\) is the upper bound on \(|z|\). This avoids sampling a
discontinuity inside the last accepted VEGAS cell. Pointwise calls to
`hc_event` and `hc_event_part` keep the physical angle and return zero outside
the cut. Use `--no-map-cut` to restore the earlier rejection sampling
or when histogramming physical angles from the host coordinates. A
coarse integration with rejection can underestimate its error if both
points in the boundary cell fall on the same side of the cut. Mapping
does not change the measurement or the separate resolved-jet integral.

For incident gluons the initial collinear subtraction uses the MSbar
prescription at the model Z mass. The four-gluon calculation has its own
jet definition, soft and collinear slicing parameters and resolved integral.
See the export manifest and the launcher help. The two hosts share this
resolved integral and its error. Vary the slicing parameters to check
systematic errors. Keep the soft energy fraction below the jet transverse
momentum threshold in units of the beam energy. The launcher also requires
`delta_c < delta_s (1 - cut^2) R^2 / 4`. This precaution keeps the collinear
slicing scale small compared with the jet resolution. A stability check
is still necessary, particularly when changing the jet radius.
No parton densities are folded in.

The positive and negative parts of a signed integrand are sampled separately.
Inspect `components.tsv` and `rates.tsv`. A tight veto can give a large
negative correction, especially for light quarks. A negative fixed-order
sum is a diagnostic of the expansion and cannot serve as a physical event
rate.

### Measure tagged jets and compare directly with MadFKS

For two photons producing a quark pair, use this command for the
Born plus QCD result. The third jet is unrestricted.

```sh
d=examples/results/photon-bottom-jets
"$b/hepcat-loop" models A A b B --spinas "$d"
python3 "$d/run_hosts.py" --build "$b" --spinas "$SP" --calchep "$CH" --madgraph "$MG" \
  --tagged-jets --qcd-only --roots 500 --cut .8 --tag-pt 40 --jet-radius .4 --map-cut \
  --radiation-fraction .08 --jet-draws 393216 --jet-seed 65526 \
  --points 85 --iterations 3 --radiation-samples 96 --seed 11941
```

At this order the event contains two massive quarks and possibly one
gluon. Form anti-kT jets using rapidity, azimuth and momentum addition.
Require two different jets containing the quark and antiquark, each
with pT at least 40 GeV and |cos θ| below 0.8 in the beam frame.
The transverse cut must leave the accepted Born interval unchanged.
The gluon energy fraction separates two integration regions. Below the
separator the real contribution includes migration across the angular
cut in either direction. The separator is arbitrary for this observable.
Supported incident states are two photons and the semileptonic
annihilation current. Removing `--qcd-only` restores the electroweak
correction with the original photon veto.

Both hosts share one finite SPINAS integral for the change of measurement.
Its error enters each rate once. The redistributed weight is valid for
total rates only. Use separate seeds and increase `--jet-draws` to test
convergence. The common integral makes the two rate errors correlated.

To run a separate generator, subtraction and Monte Carlo calculation
for bottom, charm and top, run the following from the checkout root.
The program requires MG5_aMC 3.8.1 and a new output directory.

```sh
python3.11 tests/SM-1-loop-inventory/native-top/compare-jets.py \
  --build "$b" --spinas "$SP" --calchep "$CH" --madgraph "$MG" \
  --channels b c t --output tests/results/matched-jets
```

See the [comparison](../../tests/SM-1-loop-inventory/native-top/comparison.tsv)
and the [native run and resolution controls](../../tests/SM-1-loop-inventory/native-top/README.md).
The light masses require an explicit numerical replay. The separate
`--native-ufo` veto reference uses different cuts and is rejected here.

For a wider study of massive quark channels, `--dressed-veto` also
accepts a hard gluon recombined with a quark. Alternatively use
`--resolved-jets` to admit an additional jet with two distinct hard
quark tags. Add `--central-tags` to cut both tagged jet angles in this
extra region. The energy threshold is physical in these two modes.
The [survey](../../tests/SM-1-loop-inventory/README.md#changing-the-jet-measurement)
details the beam, recoil and exchange cuts. For four gluons, use
`--second-jet-fraction` from 0.5 to 1 for an asymmetric dijet cut or
`--count-jets` for an inclusive count with a common threshold.

### Run the quark Yukawa couplings

The particle-list exporter accepts a separate Yukawa mass scale for
electroweak boson pairs producing quarks and for inclusive Higgs decays
to quarks. For example, from the repository root with the build and
external tools configured as above, use

```sh
d=tests/results/hh-up-running
"$b/hepcat-loop" models h h u U --spinas "$d"
python3 "$d/run_hosts.py" --models models --build "$b" --spinas "$SP" \
    --madgraph "$MG" --calchep "$CH" --map-cut --resolved-jets \
    --tag-pt 40 --jet-radius .6 --yukawa-scale 500
```

The last number is in GeV. Omitting the option keeps the original on-shell
calculation. For a decay export such as `h u U`, omit the jet and angular
options and use `--yukawa-scale 125`. Use a new output directory when changing
the scale. An unmatched on-shell UFO veto comparison is rejected.

The integration directory records the scheme in `inputs.json` and the six
input and running masses, ratios and finite counterterm shifts in
`provider/yukawa/yukawa.tsv`. In that folder the matched Born and virtual
QCD expressions are given in LaTeX and Wolfram Language at the specified
couplings. For scattering they use the same spin selectors as the host.
The original project formulas remain in the on-shell scheme.
To produce only the matched formulas, run

```sh
"$b/hepcat-loop" models --yukawa-formulas hh u 500 tests/results/hh-running-formulas
"$b/hepcat-loop" models --yukawa-formulas h u 125 tests/results/h-running-formulas
```

Only the scalar quark vertices run. The external masses, propagators and
mass counterterms are unchanged. In the QCD sector the same scalar vertices
enter the Born amplitude, virtual amplitude, real gluon emission and soft
subtraction. Each insertion also contributes its finite OS to MS-bar
counterterm once to the virtual amplitude. The separately infrared-finite
electroweak correction uses the original Born amplitude for interference
and photon subtraction. The total counts the running Born term once.
See the [running inputs](../../tests/SM-1-loop-inventory/yukawa-inputs/README.md)
and [independent MadLoop check](../../tests/SM-1-loop-inventory/yukawa-reference/README.md).

For an independent integration of the four light-quark benchmarks, follow
the [MadFKS instructions](../../tests/SM-1-loop-inventory/native-yukawa/README.md).
The two host runs above share an integrand. The separate driver uses
MadGraph and MadLoop matrix elements and MadFKS subtraction in private
exports with matched counterterms, massive-beam checks and jet cuts.
Run `python3 -B tests/SM-1-loop-inventory/native-yukawa/compare.py` to
recheck the stored comparisons without running external programs.

### Compare radiation at individual points and after integration

For a survey of all 197 families, use the
[reproduction commands](../../tests/SM-1-loop-inventory/README.md#reproduce-the-197-family-survey).
The [complete radiation table](../../tests/SM-1-loop-inventory/radiation-rates.tsv)
reports both host integrals and a separate MadGraph and MadLoop integral
for each crossing. It includes 6,176 two-body checks and 299,080 real-emission
checks. Of the real checks, 297,094 are resolved five-gluon events. The
other 196 families contribute 1,986 fixed radiation points in total.
The launcher never uses these results as input.

The sign of the integrated sum agrees in all three calculations for
each of the 197 crossings. The sums are negative for 109 of the 135
quark channels and for the four-gluon coefficient. All 61 colorless
channels give positive sums. For a color-singlet quark pair of mass
$m$ per quark, put $b=\operatorname{arcosh}(\sqrt{s}/(2m))$. The
change from the soft logarithm alone, relative to the Born contribution,
when moving the energy limit from the beam energy to $E_{\max}$ is

$$
\frac{2 C_F\alpha_s}{\pi}
\left[2b\coth(2b)-1\right]\log\frac{2 E_{\max}}{\sqrt{s}}.
$$

At the benchmark point this term is about $-6.43$ for up quarks,
$-2.32$ for bottom and $-0.252$ for top. It illustrates why the veto
can overwhelm the Born term. The complete finite correction also
contains hard and virtual terms. This argument does not apply to the
four-gluon result. That coefficient uses gluon jets, excludes massive
quark pairs and includes initial-state factorization. Neither a change
of integration host nor more samples removes a large physical logarithm.

The largest absolute differences in units of the combined sampling
error are 2.68 for CalcHEP and 2.40 for MadEvent. Individual relative
sampling errors reach 18% and 24%, respectively, and 16% for the
reference. These comparisons test consistency. They do not establish
precision predictions or an independent check of the shared subtraction
prescription.

For one exported project, set `UFO` to the extracted
[loop_qcd_qed_sm directory](../../tests/checks/sm-loop-madloop/README.md#running-the-test).
Use a full
checkout with `tests/checks`, NumPy, mpmath, SymPy, GNU Fortran with
quadruple precision and the matching model-1 parameters. From the root,

~~~sh
d=examples/results/loop-aa-electrons
"$b/hepcat-loop" models A A e E --spinas "$d"
python3 "$d/run_hosts.py" --build "$b" --spinas "$SP" --calchep "$CH" \
  --madgraph "$MG" --native-ufo "$UFO" --points 20 --iterations 3 \
  --reference-points 16 --reference-samples 512
cat "$d/integration/native/comparison.tsv"
~~~

For a W pair produced by two bosons, the generated SPINAS client prepares
the symbolic expression once per channel. To share the spin evaluations
across e.g. four allocated CPUs, add `--spin-workers 4`. The default is
one. The callback recomputes the integral tables at each angle and
combines the projections in the same order for every worker count.

The optional `--reference-seed` and `--reference-real-seed` select
the MadLoop angles and the MadGraph radiation draws, respectively.
The veto comparison records both in `native/sampling.json`. For four
gluons use just `--reference-seed`. The independently derived real seed
is recorded in `native/diagnostics.json`.

These modest settings are a reproducibility check. Raise the sample counts
to quote a precision rate. In this example the host uses 32 draws per
radiator at each Born angle. MadLoop supplies the independent virtual
interference at 16 random angles, with two draws per stratum. A separate
MadGraph standalone program evaluates 512 real emissions per angle. Its
driver reconstructs the on-shell momenta in binary128 from the beam
energy, the emitted momentum, the pair direction and the UFO masses.
This protects the comparison inside narrow collinear cones.

`native/points.tsv` compares the Born term, finite interference, pole
coefficients, integrated subtraction and real matrix elements, including
a soft sequence down to \(2E/\sqrt{s}=10^{-6}\). Virtual differences are
normalized to the Born square. Real differences use the real square.
`native/integrand.csv` records how the pole-free rate is assembled.
The signed integrated difference and its combined sampling uncertainty
appear in `native/comparison.tsv`. The MadGraph and MadLoop calculation
uses the same observable and a separate numerical integration. This
checks the external matrix elements without assuming that an inclusive
MadFKS run has the same measurement. For four gluons both calculations
use the same slicing formula and jet selection, with independent matrix
elements and a separate real sample. The jet test saves its event
checks and a diagnostic summary.

These comparisons are optional. Neither MadLoop nor the validation
drivers enter the symbolic constructor or the SPINAS weight. To add
a reference to an existing pair of host surveys, run
`python3 csource/sm_loop_hosts/compare.py "$d/integration" --madgraph "$MG" --native-ufo "$UFO"`.
Keep the generated provider until this check is finished.

### Inclusive decays

The inclusive decay calculation combines the project’s virtual interference
with integrated photon radiation and, when appropriate, integrated gluon
radiation. The Born contribution enters once. With the original on-shell
Yukawa prescription the signed fixed-order sums for h to d D and h to u U
are **negative**. The correction exceeds the Born term, making a width
prediction unreliable. At a Yukawa scale of 125 GeV these two sums
are positive. Only for a constant signed inclusive decay does
the launcher integrate its magnitude and restore its sign. It writes
`signed_check.json` and `signed_check.tsv` in place of `rates.tsv`. The raw host
totals for this check are magnitudes. Never use these as physical widths.
For \(hh\to hh\) the weight can change sign within the acceptance.
Writing the tree amplitude as \(B\) and the renormalized one-loop
amplitude as \(V\), the two surveys in each host compute

\[
 \int d\Phi\,|B+V|^2-\int d\Phi\,|V|^2
 =\int d\Phi\,\left(|B|^2+2\,\mathrm{Re}(B^*V)\right).
\]

Both use the same cuts, flux and identical-particle factor. The
loop square cancels. See `components.tsv` for the separate integrals
and seeds. The reported error combines the two sampling errors in
quadrature. Negative weights in an unsigned survey stop the calculation.


### Compare integrated rates with native MadGraph

For a process whose leading rate is a loop square, add `--native-ufo`
to run a separate integration with MadLoop and MadEvent. Start with
the two-photon decay. Set `UFO` to the extracted `loop_qcd_qed_sm`
directory including `restrict_with_b_mass_no_widths.dat`. Use MG5_aMC
3.8.1 with its Fortran toolchain, Python 3.9 or later and the matching
[HEPCAT build](SM-one-loop-catalog.md#build-and-inspect).

~~~sh
d=examples/results/width-hAA
"$b/hepcat-loop" models h A A --spinas "$d"
python3 "$d/run_hosts.py" --build "$b" --spinas "$SP" \
    --calchep "$CH" --madgraph "$MG" --native-ufo "$UFO"
cat "$d/integration/native/comparison.tsv"
~~~

For partonic scattering, for example \(gg\to\gamma\gamma\), use
`models G G A A` and a new directory. The scattering options
`--roots 500 --cut 0.8 --points 200 --iterations 4` are the defaults.
Start with fewer points to check a new installation. MadEvent may
increase the number of calls. For light quarks the precision checks
and the evaluation of the massive loop can make these runs slow.

The independent job generates its own amplitudes from the UFO in a
private copy of MadGraph. It takes the physical masses, Yukawa inputs,
couplings, scale, energy and acceptance from the export. The beams have
no PDFs and all widths vanish. For scattering the native cut is applied
by MadEvent to the daughter momentum in the partonic center-of-mass
frame. With incident gluons the card coupling is evolved from the
MadEvent reference scale of 91.188 GeV to the requested scale. The
separate MG job has no link to the SPINAS callback.

Look in `integration/rates.tsv` for the two HEPCAT results and
`integration/native/rates.tsv` for the independent integral.
`comparison.tsv` reports the difference divided by the native value.
For independent scattering runs it also gives the difference in units
of the combined sampling error. For an isotropic two-body decay,
rounding and integration constants can dominate the reported sampling
error. Compare widths directly. The program rejects missing results,
mismatched cuts and signed NLO inputs to the loop-square comparison.
An observable with a tree contribution needs a separate treatment of
the interference and, where applicable, the real radiation. One
cannot use the square of the loop contribution for this comparison.

You can run the independent part later, without repeating the SPINAS
integrations. For a completed two-host directory that has no native run yet,
use the first command. To compare with an existing native report use the
second command instead.

~~~sh
tool=csource/sm_loop_hosts/compare.py
python3 "$tool" "$d/integration" --madgraph "$MG" --native-ufo "$UFO"
python3 "$tool" "$d/integration" --reference "$d/integration/native"
~~~

The native runner checks the compiled input parameters and requires a
completed survey. It writes `madloop_status.tsv` with the generator's
helicity evaluation and stability counts. MadLoop code H=3 means that the stability rescue
succeeded. Code H=4 means that it failed. Failed rescues and incomplete
records stop the comparison. A fixed precision calculation may report stability
as unknown because it does not compare two orderings. Scattering defaults
to automatic precision recovery. When running the independent part
separately, `--precision double` or `--precision quadruple` selects a fixed
precision for diagnostics. The decay tests use the higher precision.
These counts concern the matrix element. They are separate from the
statistical error in the integral.

At model-1 masses the following integrated widths are in keV. Each
SPINAS width used 500,000 CalcHEP and 14,025 MadEvent evaluations.
MadGraph integrated each of its own loop squares with 365 calls.

| Process | SPINAS in CalcHEP | SPINAS in MadEvent | Native MadGraph |
|---|---:|---:|---:|
| h to AA | 10.91666775 | 10.91666794 | 10.91666787 |
| h to ZA | 6.94978313 | 6.94978325 | 6.94978308 |
| h to GG | 137.24142749 | 137.24142983 | 137.24142983 |

The largest relative difference is below `2.5e-8`. The
[neutrino widths](../../tests/checks/neutral-massive-madloop/README.md)
exercise a different calculation. They combine the Born term with a
MadLoop interference using independently calculated massive counterterms.
The two-body phase space in this reference is integrated separately.

For \(gg\to\gamma\gamma\) at 500 GeV with the default angular
cut, 12 starting points, 3 iterations and seed 8411 gave
\(0.34945\pm0.03882\) fb in CalcHEP (36 calls) and
\(0.37011\pm0.03079\) fb in MadEvent (66 accepted calls).
The native survey with automatic precision recovery gave
\(0.36642\pm0.01378\) fb in 365 samples (10 starting points, 3 iterations,
seed 23451). Of 6,000 helicity calls, 2,459 were stable immediately
and 3,541 were recovered in quadruple precision. No call failed.
The differences are 0.41 and 0.11 combined standard errors.

A diagnostic native run with `--precision double --points 160 --iterations 3`
and a separate seed of 23451 gave \(0.38869\pm0.00364\) fb in 1135 calls.
The differences are 1.01 and 0.60 combined standard errors. These short
runs test the interface. The errors describe Monte Carlo sampling and
do not include any loss of precision in the loop reduction.

### Reproducing checks

```sh
d=examples/results/loop-ee-mumu
"$b/hepcat-loop" models e E m M --spinas "$d"
python3 "$d/run_hosts.py" --build "$b" --spinas "$SP" --calchep "$CH" --madgraph "$MG" \
  --points 24 --iterations 3
cmake --build "$d/integration/provider/build" --target pair-run
"$d/integration/provider/build/spinas/pair-run" --ew-rate models 500 32 400
```

The last command checks the angular integral by deterministic quadrature.
At the default model point the electroweak result was 0.5017714 pb.
A short survey gave 0.50469 ± 0.00486 pb in 72 CalcHEP calls and
0.50112 ± 0.02434 pb in 168 MadEvent calls. Increasing the survey sizes
is advisable for precision work.

The [independent charged-pair replay](../../tests/checks/ew-pair-nlo-photon/README.md)
gives 0.501771394639 pb. It uses MadGraph real amplitudes and MadLoop
virtual results, with matched massive-lepton counterterms, separate
subtraction and quadrature. This check does not run a native MadFKS
survey. With the light-fermion approximations in the stock UFO the
virtual pole itself changes.

For an independent matrix element check, the following commands build the
event callback only and compare its angle dependence with saved MadLoop
data. The fixtures are used by the test alone.

```sh
for beam in A G; do
  d="examples/results/loop-${beam}${beam}-AA"
  "$b/hepcat-loop" models "$beam" "$beam" A A --spinas "$d"
  python3 "$d/run_hosts.py" --build "$b" --spinas "$SP" --build-only
  python3 tests/checks/sm-loop-list-host-point.py "$d/integration"
done
```

The test restores the final \(2!\) before checking the spin-averaged square
at 500 GeV and \(\cos\theta=-0.4\). The AA and GG beam results agree with
MadLoop to a relative difference below \(3\times10^{-14}\) there.
The callback returns zero at \(\cos\theta=\pm0.81\) and \(\pm1\) before
evaluating the loop. These are checks of the acceptance boundary. Neither
the two-host comparison nor these isolated points constitute a comparison
of integrated rates with independent MadLoop matrix elements.

An AA to AA integration at the same energy and acceptance with seed 8411
gave \(0.011343\pm0.000290\) pb in 132 CalcHEP calls
(`--points 45 --iterations 3`) and \(0.010706\pm0.001001\) pb in
55 MadEvent calls (`--points 10 --iterations 3`). These small runs test the
two interfaces. To reproduce them, replace `--build-only` by the desired
installation option and survey settings and choose separate output
directories with `--output`. Loop evaluation at every accepted angle can
take appreciable time even for a short survey.

## Higgs decays

Build [the native Higgs example](SM-one-loop.md) first. The following
command integrates the partial widths for two photons, two gluons and
a Z and a photon, without cuts.

```sh
b=tests/results/higgs
python3 csource/sm_loop_hosts/run.py --hepcat "$b/hepcat-sm-loop" \
  --calchep "$CH" --madgraph "$MG" --output tests/results/higgs-widths
```

For example, append `--process gg --mh 400` to select only the gluon
channel at 400 GeV. A fermion with mass zero has zero Yukawa coupling.
The defaults use the comparison point with masses 125, 173, 4.7 and
1.777 GeV for the Higgs, top, bottom and tau. The other charged fermion
masses vanish. The W contributes to both channels with photons. Use
`--help` for the full parameter list. The defaults match the loop
comparison and differ from those of the standalone C++ example.

The input parameters are recorded in `inputs.json` and the partial widths
in `widths.tsv`. The columns give the full spin and color sum, the width
from the two-body phase-space formula, the result of each integration,
the reported integration error and the relative difference. The width
is in GeV. These are the leading nonzero loop-induced rates.

A spin-zero particle decaying to two on-shell particles has an angle-independent
spin sum. The exporter evaluates this sum once at the requested mass shell.
Change masses or couplings with the export command and a fresh output directory.
Editing a numerical host's parameter card alone cannot recompute the loop.
The workers check the external masses. MadEvent assigns half the spin sum to
each equal transverse helicity and handles the identical-particle factor.
For CalcHEP the callback includes that factor. Both count the two photons or
the two gluons only once.

At the default point the widths were 9.88255855 keV for two photons,
190.889396 keV for two gluons and 6.46683411 keV for a Z and a photon. The CalcHEP integrals agreed within
1.1 × 10⁻¹³ in relative terms. MadEvent gave an
offset of 1.706 × 10⁻⁸, consistent with its
`pi=3.1415926d0` in `genps.f`. Repeating the ZA survey in a temporary
copy using `3.141592653589793d0` gave a relative difference below
5 × 10⁻¹⁴. The default export leaves this
constant unchanged.

## Gluon fusion to two bosons

These processes require the shared tensor-integral provider. The following
build uses the binary128 version of COLLIER 1.2.9 in a new directory.

```sh
b="$PWD/tests/results/sm-scattering"
bash csource/qed_nlo/build-collier-quad.sh "$MG" "$b/quad"
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DHEPCAT_QED_NLO=ON \
  -DHEPCAT_COLLIER_QUAD=ON -DCOLLIER_ROOT="$b/quad/COLLIER-1.2.9"
cmake --build "$b" --target hepcat_sm_scattering -j2
provider="$b/libhepcat_sm_scattering.so"
if [ "$(uname)" = Darwin ]; then provider="$b/libhepcat_sm_scattering.dylib"; fi
d=tests/results/gg-aa-hosts
python3 csource/sm_loop_hosts/scatter.py --provider "$provider" \
  --calchep "$CH" --madgraph "$MG" --output "$d"
for channel in ggza ggzz ggww gghh; do
  python3 csource/sm_loop_hosts/scatter.py --provider "$provider" --process "$channel" \
    --calchep "$CH" --madgraph "$MG" --points 100 --iterations 3 \
    --output "tests/results/$channel-hosts"
done
```

Here each accepted momentum point calls the HEPCAT library. Both hosts
receive physical momenta ordered by incoming gluons then outgoing bosons.
The Z comes first for a Z and a photon. The positive W comes first for
a W pair. This calculation uses the identity quark mixing matrix. The HEPCAT provider sums the contributing quark amplitudes
coherently, including the scalar exchange when present, before squaring.
The provider averages over gluon colors and helicities. The callback divides
by two for identical particles. No parton distributions, running couplings
or parton shower are included.

| Option | Final particles | Partonic energy in GeV | Symmetry factor |
| --- | --- | ---: | ---: |
| `ggaa` | γ γ | 100 | 1/2 |
| `ggza` | Z γ | 250 | 1 |
| `ggzz` | Z Z | 250 | 1/2 |
| `ggww` | W⁺ W⁻ | 250 | 1 |
| `gghh` | h h | 400 | 1/2 |

The cut is `|cos(theta)| < 0.8` in the
partonic center of mass, where the angle is between the first gluon
and the first final particle. All external particles are on shell.
The defaults are MZ = 91.188 GeV, MW = 80.41900244575616 GeV
and mh = 125 GeV with zero widths. The six massive benchmark quarks
have masses of 173, 4.7, 3.5, 2.5, 1.5 and 1 GeV in
t, b, c, s, u, d order. The light masses here are test values chosen
to compare six massive flavors. For two photons,
`--mc 0 --ms 0 --mu 0 --md 0` includes four massless quarks. Both programs use alpha = 1/132.507 and alpha_s = 0.118
by default. The scattering provider determines the weak angle from
the W and Z masses. Regenerate the project to change masses, couplings or the cut.
For example, use `--roots 300 --cut 0.7` and a new output directory.

The cross sections and reported statistical errors are in pb in
`rates.tsv`. The short default survey is a check. Increase `--points`
and repeat with different `--seed` values for precision work. The counts
have different meanings. CalcHEP reports all production samples on the
frozen grid. MadEvent reports nonzero points and increases the proposal
count between iterations. The two hosts' statistical errors need not match.

The following check uses the generated settings for the default run.
It tests the CalcHEP numerical interface and the MadEvent callback
at specified angles and integrates the native provider independently
of both hosts with a 16- and a 32-node Gauss rule. For the other
channels change `d` to the appropriate output directory and replace
`ch-ggaa` by the matching name, for example `ch-ggww`, in the include path.

```sh
c++ -std=c++17 -O2 -I"$d/ch-ggaa" -Icsource/sm_loop_hosts/scattering \
  -Isource/internal/export -I"$CH/include" "-DHEPCAT_CALCHEP_ROOT=\"$CH\"" \
  tests/checks/sm-loop-hosts.cpp -L"$b" -Wl,-rpath,"$b" \
  -lhepcat_sm_scattering -o "$d/check"
"$d/check"
```

The MadEvent exporter generates one auxiliary phase-space channel.
It removes the auxiliary matrix-element calls before compiling the
survey worker. Run the supplied driver instead of launching the auxiliary
model or a separate helicity-recycling build. The scattering callback
supplies a spin and color sum for integration. It does not generate
polarized or color-selected events. CalcHEP uses the numerical interface
directly. The original HEPCAT model, provider and host installations
must remain accessible when rerunning the workers.

## Inclusive Z and W partial widths at NLO in QCD

For massless quarks, HEPCAT combines the virtual correction, integrated
subtraction terms and the finite real-emission remainder before exporting
the inclusive width. Build the current example and integrate all six channels
with the same host installations used above.

```sh
b=tests/results/current
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release
cmake --build "$b" --target hepcat-sm-current
python3 csource/sm_loop_hosts/currents.py --provider "$b/hepcat-sm-current" \
  --calchep "$CH" --madgraph "$MG" --output tests/results/current-hosts
```

Use `--process zup wud` for just one neutral and one charged current.
The default masses are 91.188 and 80.41900244575616 GeV, with
α = 1/132.507, αₛ = 0.118 and unit mixing for the indicated charged
currents. Override them at export with `--mz`, `--mw`, `--alpha` and
`--alpha_s`. The integrals and input parameters are recorded in
`widths.tsv` and `inputs.json`.

| Channel options | Massless flavors | Inclusive width per channel (GeV) |
| --- | --- | ---: |
| `zup`, `zcharm` | Z → u ū, c c̄ | 0.301014364587 |
| `zdown`, `zstrange` | Z → d d̄, s s̄ | 0.386012353901 |
| `wud`, `wcs` | W⁺ → u d̄, c s̄ | 0.708334547117 |

The inclusive weight already contains the final spin and color sum
and the initial spin average. The hosts integrate this constant over
the two-body measure with distinguishable daughters, giving Γ = weight / (16πM)
for parent mass M. CalcHEP
uses the physical particle names. MadEvent uses scalar labels for
the phase space and the physical parent mass. The exporter removes
the auxiliary amplitude calls, preserves the mass precision in the
generated Fortran parameter file and disables unweighted event output.

All six widths agreed with the analytic phase-space integral within
7.1 × 10⁻¹⁴ in CalcHEP and 1.71 × 10⁻⁸ in MadEvent, with the same
π convention as above. These checks cover normalization only. The
inclusive weight cannot predict a resolved jet distribution, accept
cuts on the daughter momenta or generate differential NLO events.

## Real gluon radiation and an invariant-mass jet cut

The separate driver `real_current.py` integrates each of the six
massless-quark channels on three-body phase space. Use the build directory
from the preceding example.

```sh
cmake --build "$b" --target hepcat-sm-current hepcat_sm_current
library="$b/libhepcat_sm_current.so"
if [ "$(uname)" = Darwin ]; then library="$b/libhepcat_sm_current.dylib"; fi
python3 csource/sm_loop_hosts/real_current.py --provider "$b/hepcat-sm-current" \
  --library "$library" --calchep "$CH" --madgraph "$MG" --ycut 0.1 \
  --output tests/results/current-real
```

Use `--process zup wud` for a shorter run. At each point the host passes
the quark and antiquark energy fractions, twice their energies in the
parent rest frame divided by its mass M, to `hepcat_current_real`.
Let R denote the real-emission weight and D the sum of local dipoles.
Count three resolved jets when every pair satisfies
`(p_i + p_j)^2 / M^2 > ycut`. The cut must lie strictly between 0 and 1/3.
Each host separately integrates three contributions.

| Piece in `real.tsv` | Integrand | Contribution |
| ---: | --- | --- |
| 0 | R − D | Inclusive finite remainder |
| 1 | R in the resolved region, zero elsewhere | Three-jet width |
| 2 | R outside the resolved region, minus D everywhere | Two-jet finite remainder |

The driver restores the minus sign for pieces 0 and 2 after integrating
their positive magnitudes. The last two pieces must sum to the first.
The normalized column divides by Γ₀ αₛ C_F / (2π), where Γ₀ is the
Born width and C_F is 4/3. The exact normalized inclusive remainder
is −1/2. The output `widths.tsv` adds the Born width and the finite
sum of the virtual and integrated dipole corrections to pieces 0 and
2. This gives the inclusive and two-jet NLO QCD widths. The resolved
three-jet rate first appears at this order.

The two hosts integrate the same HEPCAT provider. The MadEvent labels
stand for three distinct massless daughters. No unweighted events are
produced. The runs can reuse random sequences, so the individual errors
should not be combined as if the estimates were independent.

### Quark beams producing leptons

Use `hepcat-loop models u U E e --require-crossing --list --spinas "$d"`
for $u\bar u\to e^- e^+$. Run the exported `run_hosts.py` with the
same model masses and cuts as the independent integration. The optional
MadLoop callback for `quark_leptons` uses the physical angle of the
outgoing lepton, uniform angular strata and both QED and QCD radiation.
The two incident color charges give $-4/3$ times the Born weight in
their color correlation. The callback tests the matrix elements on
shared samples. The separate native MadFKS integration tests the
integrated rate with its own subtraction and sampling.

### Resolved final gluons on one quark line

With model 1, all six quarks are massive. A final gluon can split into
two collinear gluons even when all the quarks are massive. We define an
exclusive jet rate for these channels and include real gluon emission
over the whole three-body phase space allowed by the measurement.
The following commands use the same exports as a point calculation.
Here `$b` is the CMake build, `$SP` is the SPINAS tree and `$CH` and
`$MG` are the CalcHEP and MadGraph installations.

~~~sh
d=tests/results/jet-up
"$b/hepcat-loop" models A u G U --require-crossing --list --spinas "$d"
python3 "$d/run_hosts.py" --build "$b" --models models --spinas "$SP" \
    --calchep "$CH" --madgraph "$MG"
~~~

To integrate $u\bar u\to gg$ use the gluon fusion export and specify
the physical order in the generated script.

~~~sh
d=tests/results/up-two-jets
"$b/hepcat-loop" models G G U u --list --spinas "$d"
python3 "$d/run_hosts.py" --build "$b" --models models --spinas "$SP" \
    --calchep "$CH" --madgraph "$MG" --physical-order u U G G
~~~

The inverse uses CPT for the two-body terms. The code permutes the
color correlations, changes the initial average and builds both
five-point real amplitudes with the requested beams. For $gg$ in
the final state the host divides by $2!$. In the resolved three-gluon
contribution the integration chooses the gluon with the least
transverse momentum as the extra particle. The three equivalent
choices cancel the extra factor of three in $3!$.

At 500 GeV we cluster final quarks and gluons by anti-$k_T$ with
radius 0.4 in rapidity and azimuth, using four-momentum addition.
Keep jets above 10 GeV in transverse momentum. Require two jets for
a quark and gluon or two gluons, and one jet for a gluon recoiling
against an electroweak boson. A final quark must be in an accepted
jet. A tagged photon has energy above 10 GeV. Veto additional photons
above 10 GeV. The two tags satisfy $|\cos\theta|<0.8$ in their
common rest frame, using a rotation-free boost. With a massive
electroweak boson and a quark on opposite sides of the reaction
require $(p_V-p_q)^2<-p_{T,\min}^2$ before clustering. This excludes
the physical intermediate-quark pole and the narrow region beside
it. A cut at zero alone can leave a very large contribution when
the quark mass is small. The default is $-100\ {\rm GeV}^2$.

Use `--tag-pt` and `--jet-radius` for the jet selection and
`--radiation-fraction` for the photon veto. The gluon calculation
uses two-cutoff phase-space slicing with $2E_g/\sqrt{s}<10^{-3}$
in the soft region and $2p_i\cdot p_j/s<10^{-6}$ in the hard
collinear region. These are numerical parameters. Repeat at smaller
`--soft-slicing` and `--collinear-slicing` values to assess the
cutoff error separately from the statistical error. An incident
gluon also requires the reduced-energy $\overline{\mathrm{MS}}$
convolution. This is a fixed-beam coefficient with no PDF.
Check `integration/inputs.json` for the actual cuts and beams.
The two signed rates and sampling errors are in `integration/rates.tsv`.
