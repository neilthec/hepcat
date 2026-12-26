# Massive parton tests with an observed gluon jet

This independent check covers 90 beam choices with a final gluon. The other
48 crossings are in `../compton-fks`. The common list comes from
`../compton-g/order.py`. HEPCAT and SPINAS do not supply a matrix element
or a subtraction term to the reference.

## Measurement

Use two fixed partonic beams at 500 GeV, with no PDFs and zero widths. The
three scales are set to the model Z mass. The incoming gluon coefficient
uses the MSbar convention. Negative coefficients are retained.

* For a massive electroweak boson (W, Z, h) and a quark on opposite sides
  of the reaction, require their momentum difference squared to be
  less than −100 GeV², the negative square of the jet pT cut. Do this on the actual particles before clustering, including
  a quark that subsequently merges into a jet. This removes a real
  on-shell exchange in the zero-width calculation.
* Cluster all final gluons and massive quarks with the native FastJet
  inclusive anti-kt algorithm at R = 0.4 using rapidity and azimuth and
  four-momentum recombination. Keep jets with pT above 10 GeV. Require
  exactly two jets when both Born daughters are colored, otherwise one.
  When the Born state contains a final quark, require a retained jet
  containing that quark.
* In a process with an identified final photon, require exactly one
  photon above 10 GeV in the beam CM. In all other cases veto every
  photon above 10 GeV. Use no photon recombination. This counts both
  assignments of two identical photons.
* Form the two hard tags from the accepted jets and any tagged boson.
  Boost them to their common rest frame along their total momentum,
  preserving the axes. Require |cos(theta)| < 0.8 relative to the beam
  axis. There is no additional gluon energy veto.

With nonzero quark masses, the native FKS splitting finder excludes
g to q qbar because neither daughter is massless. A hard additional
massive pair is a different exclusive final state. This treatment of
flavor must be revisited in a massless-quark model. The program checks
the generated real matrix for exactly the requested initial species and
one extra g (QCD) or photon (QED). It checks the Bose divisors of the
Born, virtual and real terms. For q qbar to three gluons, the two
possible final gluon sisters share a native sector. Its color-linked
leg set still includes both gluons.

## Independent reference and precision

The calculation uses MG5_aMC 3.8.1 on private generated exports. It keeps
MadFKS's real matrix, sectors, subtraction, remnant and fixed-order MINT
integration. The EWR2-massive model, removal of its built-in UV terms,
local on-shell insertions, light-quark rational terms and two-component
color interference follow the external tests in `../../native-neutral`
and `../compton-g`. The inverse spin sum uses the crossed pair local
variation with the actual incident average. The two-gluon transfer retains
both ordered generators and their interference. The compiled check
compares the Born, pole and finite insertion at three energies, angles
and scales per contribution, including the missing light-quark mass
part of the gluon self-energy rational term.

These are modified reference exports. Beam kinematics, precision repairs
and convergence checks are shared with `../compton-fks`. In particular,
the original incident-gluon pole repair covered a single radiated gluon.
In these channels the momentum difference or sum can involve any two
external gluons. The extended repair evaluates the same two on-shell
momenta through their direction difference, with the incoming or outgoing
sign. It leaves the generated ALOHA numerator intact. A pilot for
G u to G u had two failed trials in the first 100-point soft test.
The original seed 32 on a private copy reproduced the two failures.
All four soft sectors and both collinear sectors then passed all 100
trials each with the repaired denominator. Reproduce a comparison from
the archived pilot directory with

```sh
python3 ../compton-fks/vector_soft.py ORIGINAL_REF NEW_LOG_DIRECTORY --pairs 3 --gluon-jets
```

The first Z u to G u QCD trials used a transfer squared strictly below
zero. At the upper endpoint the exchanged light-quark denominator was
still as small as the squared quark mass. The 2,048-point trial gave
114 ± 29 pb, but the 32,768-point trial gave 139,714 ± 29,087 pb.
Keep these as diagnostics of the nearly singular region only. The
comparison uses a common 10 GeV minimum spacelike transfer, recorded
as `minimum_transfer_GeV` in the public host data. The native audit
checks the corresponding bound in the actual linked cut. A host lacking
that setting on an affected channel is unverified.

The initial diagnostic run used 2,048 points per production iteration
and 256 per grid iteration. It is separate from the 32,768-point study.
Retain both logs. The first q qbar to gg QCD audit expected four sectors
before the identical final-sister reduction was accounted for. Check
the exact resulting three-sector map and the full color-linked lists.

## Sampling a small spacelike transfer

When an incident boson of mass $M$ can decay to the two quark flavors,
a hard gluon almost parallel to the quark beam can leave the other two
particles with invariant mass close to $M$. In that narrow band, the
accepted contribution can concentrate just above the cut on
$T=-(p_{\rm boson}-p_{\rm quark,out})^2$. A survey with too few events
there can underestimate both the rate and its statistical error.

The public host keeps the broad proposal for 70% of the draws in these
channels. For the rest it samples the beam angle logarithmically and
concentrates the gluon energy fraction near $1-M^2/s$. In the rest frame
of the recoiling pair, $T$ is linear in the cosine of the outgoing quark
angle relative to the boosted boson. This lets us sample $T$ directly
with density proportional to $1/(T+m_{\rm quark,in}^2)^2$ over its
allowed interval above the cut. We evaluate the sum of the two weighted
densities for every accepted event. An empty interval contributes zero.
The measured jets, transfer cut and matrix elements are unchanged.

## Running and auditing

Run from this directory. Supply a private output location for each
index. Even indices include the Born contribution and QCD correction,
odd indices include only the electroweak correction. Independent seeds
give the variance of their sum by quadrature.

```sh
python3 -B -m unittest test_jets
python3 -B check_native.py
python3 -B jet_native.py --list
python3 -B jet_native.py --mg "$MG5" --ufo "$UFO" --work "$RUNS/1/0" --index 0
python3 -B jet_native.py --mg "$MG5" --ufo "$UFO" --work "$RUNS/1/1" --index 1
python3 -B jet_native.py --audit --work "$RUNS/1/0" --index 0
python3 -B jet_native.py --report --work "$RUNS" --hosts "$SPINAS"/* --output "$CHECK"
```

A host run requires both `rates.tsv` and `inputs.json` for that reaction.
Only the same model, cuts, tagged-jet settings and finite numerical values
are eligible for comparison. The slicing cutoffs are HEPCAT controls.
MadFKS performs its own subtraction. At fixed z in the incident-gluon
convolution, the reduced squared invariant is m² + z(s−m²), where m is
the quark mass. At zero rapidity and 10 GeV pT, z starts near 0.0016
for a light quark. This low-energy region can give a large signed beam
coefficient. Varying the slicing parameters separately is a useful check.
Do not infer a passing integrated comparison from a pole or soft test.

## Reproducing the HEPCAT calculation

The [host commands](../../../../Documentation/Source/SM-loop-hosts.md#resolved-final-gluons-on-one-quark-line)
run both surveys from a normal SPINAS export. To repeat every ordering,
set `b`, `SP`, `CH` and `MG` as there. Use a new output name for each run.
From the repository root,

~~~sh
s=tests/SM-1-loop-inventory/scattering
out="$PWD/tests/results/gluon-jet-comparison"
for i in $(seq 0 89)
do
    python3 -B "$s/nu-fks/hosts.py" --final-gluon --index "$i" \
        --project "$out/projects/$i" --records "$out/records" \
        --build "$b" --spinas "$SP" --calchep "$CH" --madgraph "$MG"
done
~~~

The driver calls `hepcat-loop` and the generated `run_hosts.py`,
checks the physical beam order and archives their reports. To repeat a
survey at higher statistics with an independent seed, use a fresh output
directory and append `--seed "$((25711+i))" --points 192 --iterations 4
--radiation-samples 64` to the host command.

The sampling test checks the boost, inverse transfer map and density
for either beam and daughter ordering, including unequal masses. For a
separate check of the two infrared poles use the generated gluon
client, the same color correlations and the analytic unresolved terms.
These checks do not run or validate either integration.

~~~sh
"$b/hepcat-loop" models G G U u --list --spinas "$out/source"
cmake -S "$s/gluon-jets" -B "$out/build" -DHC_PROJECT="$out/source" \
    -DSPINAS_ROOT="$SP" -DHEPCAT_BUILD="$b" -DCMAKE_BUILD_TYPE=Release
cmake --build "$out/build"
"$out/build/jet-sampling"
python3 -B "$s/gluon-jets/poles.py" "$out/build" models
~~~
