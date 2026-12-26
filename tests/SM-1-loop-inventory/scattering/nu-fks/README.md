# Native MadFKS integration for neutrino scattering

The reference calculation uses MG5_aMC 3.8.1 for a neutrino or
antineutrino scattering from a massive charged fermion. There are
96 neutral-current channels once the lepton in the same doublet is
excluded. For each quark or antiquark run the electroweak and QCD
corrections separately. The electroweak run includes the Born term.
The QCD run omits it. The 168 integrations use independent seeds.

The labelling and phase-space conventions agree with the HEPCAT
two-body measurement. At 500 GeV the tagged pair must satisfy
`|cos(theta)| < 0.8` in its rest frame. The photon or gluon energy
must be at most 10 GeV in the incident center-of-mass frame. Both
incident particles are fixed, with zero widths and no parton densities.
Use the same massive electroweak UFO, on-shell inputs and fixed scale
`mu = MZ` as in `../../native-neutral`.

From the repository root, point `MG` at a built MG5_aMC tree, `UFO`
at the massive loop model, and `hosts` at the root containing one
directory per HEPCAT integration with `inputs.json` and `rates.tsv`.
Use a fresh numeric run identifier under the native directory.
The physical channel indices differ from the native correction indices.

Run `python3 -B tests/SM-1-loop-inventory/scattering/nu-fks/check_exports.py --build "$b"`
to check the 918 distinct requests handled by the shared scattering launcher.
It calls `hosts.py --export-only` to regenerate each project and verify
the requested beams, outgoing labels and correction orders before starting
expensive runs. It uses the same export command as a rate calculation.
It creates no cross section or validation record. For one reaction, use
`hosts.py --index 0 --build "$b" --project "$out" --export-only` with
a fresh directory to keep the project and inspect `run_hosts.py`.
Use the latter for the two muon examples below.

~~~sh
driver="$PWD/tests/SM-1-loop-inventory/scattering/nu-fks/transfer.py"
out="$PWD/tests/results/nu-transfer"
python3 -B "$driver" --channels
python3 -B "$driver" --list
for i in 0 1
do
  python3 -B "$driver" --index "$i" --work "$out/native/1/$i" \
    --mg "$MG" --ufo "$UFO" --points 32768 --grid 2048
done
python3 -B "$driver" --report --work "$out/native" --hosts "$hosts" \
  --output "$out/report"
~~~

The driver loads no HEPCAT amplitudes or integration weights. MadLoop
evaluates the virtual correction in the scattering channel. The local
interference uses the independent on-shell input variations from
`../inclusive_ct.py`. For the charged mass `m` and spacelike transfer
`t`, the left and right diagonal weights are `(s - m^2)^2` and
`(u - m^2)^2`. Interchange them when exactly one incident particle
is conjugated. The mixed weight is `m^2 t`. Differentiating the two
chiral couplings and the neutral denominator gives the local variation
in `variation.f`. The charged fermion's color multiplicity cancels its
initial average. The reference checks the Born normalization and
reorders the two final slots if MG permutes the daughters. The combined
rate restores the single active incident neutrino helicity with a
factor of two. Raw rates in `orders.tsv` retain the MG average.

The fixed-beam phase-space and small-mass safeguards are shared with
the other massive native tests. The audit requires both radiation
sectors, both soft tests, all 20 pole checks, the requested cuts, and
a complete MINT run. Use `--require-complete` for the whole inventory.
A comparison beyond three combined statistical errors is flagged for
review. Retain raw runs and seeds to diagnose any such discrepancy.

To run both HEPCAT hosts for one row from the physical channel list,
use the commands in the [user guide](../../../../Documentation/Source/SM-neutral-pair.md#elastic-scattering-of-a-neutrino-on-a-charged-fermion).
For a full survey the following wrapper calls the same unmodified
exported programs and saves the original manifests, rates and signed
components in the numbered directory. Use an empty project path each
time. The index here is a physical channel, not a correction order.

~~~sh
python3 -B tests/SM-1-loop-inventory/scattering/nu-fks/hosts.py \
  --index 0 --build "$b" --calchep "$CH" --madgraph "$MG" --spinas "$SP" \
  --project "$out/project-0" --records "$out/hosts"
~~~

For a signed integral, add `--survey-workers 4` when four CPUs are available.
The wrapper passes this option to the exported launcher. It runs the two
parts for both hosts concurrently. The default uses one worker. To reuse
finished parts of an interrupted run, specify `--resume-from` with the directory
that contains its inputs.json and components.tsv. Use fresh project and
records directories and keep the same physics inputs and sampling settings.

## The charged member of the same doublet

Use `partner.py` in place of `transfer.py` and the `--partners` flag on
`hosts.py`. Use separate directories for these twelve channels. Their
electroweak order already includes the Born term. The indices run from
0 to 11 for both host and reference calculations. For instance,

~~~sh
d="$PWD/tests/SM-1-loop-inventory/scattering/nu-fks"
pout="$PWD/tests/results/nu-partner"
python3 -B "$d/partner.py" --list
python3 -B "$d/partner.py" --index 8 --work "$pout/native/1/8" \
  --mg "$MG" --ufo "$UFO" --grid 2048 --points 32768
python3 -B "$d/hosts.py" --partners --index 8 --build "$b" --spinas "$SP" \
  --calchep "$CH" --madgraph "$MG" --project "$pout/project-8" \
  --records "$pout/hosts"
python3 -B "$d/partner.py" --report --work "$pout/native" \
  --hosts "$pout/hosts" --output "$pout/report"
~~~

The additional W exchange has invariant `u` for two incoming fermions
or two incoming antifermions and `s` otherwise. The independent local
variation first adds the charged interactions to the two neutral chiral
coefficients. The left coefficient receives `g² / [2(q² - MW²)]`, where
`g` is the weak charged-current coupling. The right coefficient receives
the same factor times `m² / (2 MW²)`. Vary the couplings, denominator,
field factors and mass term before forming the interference. This keeps
the W and Z interference, including charged-lepton mass effects.
The fixed-energy cuts restrict the recoil mass to at least
`sqrt(0.96) 500 GeV`, well above the W pole.
