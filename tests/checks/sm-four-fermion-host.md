# Four-fermion scattering with unresolved photon and gluon emission

The [host launcher](../../Documentation/Source/SM-loop-hosts.md) runs
both integrations and an independent MadGraph and MadLoop comparison.
It combines the virtual terms with real radiation at the same acceptance.
The optional checks below isolate the virtual interference, whose integral
alone still depends on the infrared regulator.

## Running all three integrations for one channel

For $\nu_e e^+\to\nu_\mu\mu^+$, set `b` to the
[model-1 loop build](../../Documentation/Source/SM-one-loop-catalog.md#build-and-inspect),
`CH` and `MG` to the CalcHEP and MadGraph5_aMC 3.8.1 directories,
and `UFO` to the extracted `loop_qcd_qed_sm` model. See
[the MadLoop prerequisites](sm-loop-madloop/README.md). Use Python 3.9 or
newer with NumPy, mpmath and SymPy. From the checkout run

~~~sh
d=tests/results/nu-e-nu-mu
"$b/hepcat-loop" models E Nm m ne --spinas "$d"
python3 -B "$d/run_hosts.py" --build "$b" --spinas ../spinas \
    --madgraph "$MG" --calchep "$CH" --native-ufo "$UFO" \
    --points 12 --iterations 3 --reference-points 8 --reference-samples 1024
~~~

Read `integration/native/comparison.tsv` in the exported project for
the signed rates in pb, their statistical errors and the pulls. The
individual checks are in `integration/native/points.tsv`. This example
uses a short survey to test the interface. Increase the sample counts
for a precision study. A negative fixed-order sum can arise with a
restrictive radiation veto, particularly for light quarks. It signals
that the truncated expansion is unreliable for that observable.

## Checking the exported clients

With the same build, run

~~~sh
python3 tests/checks/sm-four-fermion-host.py --build "$b" --spinas ../spinas --jobs 2
~~~

The program exports and compiles 57 clients, including both orientations
of each semileptonic charged current. For each it compares the Born square,
single infrared pole and finite virtual interference to the saved MadLoop
results at 500 and 800 GeV. It checks that double poles vanish, the sum of
the three color insertions at each quark equals $-C_F$ times the Born
square and the massive pair cusps reconstruct the virtual single pole.
The model's charged fermion masses regulate the collinear regions.
The maximum discrepancies in the 114 checks, divided by the Born
square, were $4.3\times10^{-15}$ for the Born term, $5.5\times10^{-15}$
for the pole and $9.6\times10^{-14}$ for the finite interference.
The independent cusp check agreed within $2.0\times10^{-15}$ in the
same units.

## Repeating the comparison at new random angles

Run the virtual test on the project above in a fresh output directory.

~~~sh
python3 -B tests/checks/sm-four-fermion-madloop.py \
    --project "$d" --build "$b" --spinas ../spinas \
    --madgraph "$MG" --native-ufo "$UFO" \
    --points 12 --seed 134 --output "$d/check"
~~~

The default angular cut is $|\cos\theta|<0.8$ at 500 GeV. The program
places two independent random samples in each equal-width angular stratum
and uses the same angles for both calculations. `summary.json` reports
the angular integrals and sampling errors separately for the Born square,
the pole coefficient and the finite interference. It uses the two-body
flux with the physical incident and outgoing masses. A shared grid gives
correlated statistical errors. Pointwise differences are in `comparison.csv`.
For the example above the largest absolute difference divided by the Born
square was $1.5\times10^{-15}$. This is a sampled numerical check.

For an external set of points use `--grid filename.csv` with separate
`energy` and `cosine` columns, using one common energy. `--energy` and
`--cut` override the defaults. In this case the program evaluates each
point and leaves integration to the caller. Use `--reference-only` to run
the independent calculation alone. A private directory specified with
`--work` can retain compiled MadLoop probes for repeated runs with the
same install and model. Use one process at a time in that directory.

## Comparing infrared-finite results

For the exported project above, use the reference angles in
`virtual.csv` to integrate the real radiation and its subtraction with
independent MadGraph tree matrix elements. The default acceptance is
$2 E_\gamma/\sqrt{s} < 0.04$, with the same bound for a radiated gluon
when present. Supply the CalcHEP directory as `CH`.
Use a separate output directory for each calculation.

~~~sh
python3 -B tests/checks/sm-radiation-reference.py \
    --inputs "$d/integration.json" --virtual "$d/check/virtual.csv" \
    --mg "$MG" --ufo "$UFO" --samples 1024 --output "$d/mg-reference"

python3 -B "$d/run_hosts.py" --build "$b" --spinas ../spinas \
    --madgraph "$MG" --calchep "$CH" --output "$d/manual-hosts"
~~~

The first command uses standalone MadGraph trees, MadLoop virtual terms
with the shifts described below and an independent radiation integrator.
The second uses the exported SPINAS weights in both hosts. Compare the
rates with their statistical uncertainties. Increase the number of
angles and radiation samples for a precision result. Use the same
energy and cuts in each calculation.

## Independent calculation and conventions

`virtual.csv` contains the MadLoop results before any HEPCAT test. The
generator uses the full set of model-1 pole and Yukawa masses and zero
widths. MadLoop provides the bare loops and local rational terms. The
reference scripts supply independent massive on-shell shifts, since the
stock model's light-flavor ultraviolet terms assume massless fermions.
The phase and pole checks are those in the individual references for
[leptonic currents](leptonic-current-madloop/README.md),
[semileptonic currents](semileptonic-current-madloop/README.md),
[elastic charged pairs](elastic-pair-madloop/README.md),
[neutrino exchange](exchange-pair-madloop/README.md) and
[four quarks](quark-pair-madloop/README.md).

The columns `process` and `field` concatenate the incident and outgoing
labels, respectively, in the physical crossing. All numerical weights are
summed over final spins and colors and averaged over physical initial
states. Each incident neutrino or antineutrino has only one allowed
helicity. The independent virtual probes verify that the opposite helicity
vanishes and remove the extra factor of two in the default average for
each such incident particle. The real script checks the generated
averaging denominator independently.

The columns `ew_single` and `ew_finite` give the pole and finite parts of
$2\,\mathrm{Re}(B^*V)$ at order $e^6$. For four quarks `qcd_single`
and `qcd_finite` include **all three remaining orders**,
$e^4g_s^2$, $e^2g_s^4$ and $g_s^6$. A photon and a gluon can contribute
at the same mixed order. Combine the columns before checking infrared
cancellation. For semileptonic channels only $e^4g_s^2$ contributes
to the strong correction.

`color12` through `color34` are the six Born products with
$\mathbf T_i\cdot\mathbf T_j$ inserted and all charges outgoing.
The four-quark test constructs the singlet and octet separately in
[the independent reference](quark-pair-madloop/quark_terms.py), verifies
their three Born coupling orders against MadLoop for every spin and then
forms the correlated products. For semileptonic scattering the sole
nonzero entry is $-4|B|^2/3$ on the two final quarks.
