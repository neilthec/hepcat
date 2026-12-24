# Independent fixed-order integrations

Run the public HEPCAT project and the independent calculation in separate
directories. The comparison reads their reports only after integration.
Both HEPCAT hosts use the generated SPINAS weight. A run of that weight
in MadEvent does not by itself check its agreement with MadLoop.

## The user calculation

From the repository root, build [the one-loop CLI](../../../Documentation/Source/SM-one-loop-catalog.md).
Let $b denote that build directory and set SP, CH and MG to the SPINAS,
CalcHEP and MG5_aMC installations. For example, with two photons
producing a muon pair,

~~~sh
d=tests/results/muons
"$b/hepcat-loop" models A A M m --spinas "$d" --require-crossing
python3 "$d/run_hosts.py" --build "$b" --spinas "$SP" --calchep "$CH" --madgraph "$MG" \
    --points 24 --iterations 3 --radiation-samples 32 --seed 13471
~~~

This is a small survey. Increase the event count and use independent
seeds for a precision result. The [radiation survey](../radiation-survey.py)
and [inclusive driver](../scattering/inclusive.md) automate these public
calls. The radiation survey also requests a MadLoop and MadGraph check
with shared subtraction. That additional check is distinct from the
independent integration below. Do not modify generated HEPCAT source,
cut routines, weights or run cards for the comparison.

## The separate MG5_aMC calculation

Use MG5_aMC 3.8.1, the [loop_qcd_qed_sm UFO](../../checks/sm-loop-madloop/README.md),
gfortran and Python with mpmath, NumPy and SymPy. Set UFO to the model
directory. Use fresh work directories outside the MG installation.
The scripts copy the generator and model, create a separate export and
run bin/calculate_xsect NLO in it. The reference uses MadFKS subtraction
and MINT sampling. The changes needed for this benchmark are substantial.
A stock MG5_aMC installation does not provide the same massive UV model
and fixed massive beams. No HEPCAT amplitude or sample is an input to
this calculation. See [matching the massive on-shell prescription](ew-validation.md)
and the [two-tag study](../native-yukawa/README.md).

~~~sh
f=tests/SM-1-loop-inventory/native-neutral
python3 -B "$f/integrate.py" --list
python3 -B "$f/massive.py" --list
python3 -B "$f/four-fks.py" --list
python3 -B "$f/gluon_fks.py" --list
w="$PWD/tests/results/independent"
python3 -B "$f/integrate.py" --mg "$MG" --ufo "$UFO" --index 13 --work "$w/neutral/1/13"
~~~

Each list is a plan. No validation is implied by an entry in it.

| Driver | Processes | Integrations | Order and measurement |
|---|---:|---:|---|
| integrate.py | 54 | 90 | Two neutral bosons into a charged pair with radiation veto |
| massive.py | 55 | 79 | Charged boson channels with the same veto |
| massive.py | 45 | 81 | Inclusive annihilation to charged fermions, EW and, for 36 quark pairs, QCD |
| four-fks.py | 27 | 27 | Four quarks with both radiative orders and their interference |
| gluon_fks.py | 30 | 60 | One or two incident gluons into quarks, QCD and EW separately |
| elastic_run.py | 1 | 1 | Gluon-only dijets, QCD |
| [current-fks.py](../scattering/current.md) | 30 | 48 | Lepton exchange and charged currents |

Use 500 GeV, zero widths, no PDFs, the fixed model Z scale and on-shell
Yukawa masses. With a veto, the photon or gluon energy must be at most
10 GeV. Boost to the tagged-pair rest frame without a rotation and require
the absolute polar cosine to be below 0.8. For the inclusive runs keep
the entire angular range. With a charged lepton beam require a pair mass
above 400 GeV. With two neutrino beams keep all pair masses and undo the
native average over four initial spins after checking its denominator.
Only one initial helicity pair is physical. All rates are in pb.

For inclusive annihilation, indices 0 through 44 in `massive.py`
include the Born term and the EW correction. Indices 124 through 159
give the separate QCD correction only. Apply the same cut to the two
tagged massive fermions for both orders. The gluon is omitted from
the invariant just as the photon is. Keep the original nine purely
leptonic rates. For example, combine indices 0 and 124 for the default
electron-positron to bottom pair export. The audit checks the radiation
sectors, local variation, and Born count before summing the two orders.

For an EW Born process with final quarks and a veto, count the Born
weight once, in the QCD run. Add the signed EW correction and combine
independent sampling errors in quadrature. For four quarks keep all
squared orders in the same run. The [spin and color variation](../../checks/quark-pair-madloop/)
uses the full massive flavor spectrum. The generated local insertion
keeps all powers of the strong coupling separate. It checks the Born
weight against MadGraph before changing an interference.
The first four-quark numerical check below makes three comparisons
in each of the 27 families at different angles, scales and couplings.
The finite variation is defined at the model Z mass. Pass the squared
renormalization scale to the generated function and $\mu/M_Z$ to the
standalone check. Using $\log(\mu^2)$ in place of $\log(\mu^2/M_Z^2)$
shifts the finite part while leaving the Born term and poles unchanged.
Check the generated virtual orders directly, including their finite parts.

~~~sh
python3 -B "$f/four-check.py"
python3 -B "$f/four-point.py" --qp "$w/quarks/1/9/ref9"
python3 -B "$f/test_report.py"
~~~

## Fixed gluon beams

The quarks are massive. The incoming gluons need mass factorization.
These are partonic coefficients at $\mu_F=M_Z$ in the $\overline{\rm MS}$
scheme with no parton distribution convolution. Keep the two incident
species fixed. In the private MadFKS export, use its mapping without
event projection in the initial-state sectors. This generates the
radiation before the two-body recoil. The final-state sectors retain
their original mapping.

Let $M$ be the mass of the other beam and let $\xi=2E_5/\sqrt{s}$.
The collinear reduced invariant satisfies
$s(1-\xi)=M^2+z(s-M^2)$. Consequently both the local splitting term
and its finite remnant use $z=1-E_5/E_g$, where
$E_g=(s-M^2)/(2\sqrt{s})$. The reduced invariant must exceed both
$M^2$ and the tagged threshold. The veto lies below this endpoint.
Use this prescription only for the indicated observables. The
[gluon map](gluon_beams.py) edits a private copy of the MG5_aMC
3.8.1 templates. No HEPCAT subtraction term is supplied to MadFKS.

For gluon elastic scattering use the default two jets above 150 GeV
with radius 0.4. Do not apply the quark-pair veto to this case.
The identical-gluon divisor is already present in the native process.
Preserve the individual failed soft and collinear trial counts even
when the test suite as a whole passes.

~~~sh
python3 -B "$f/gluon-check.py"
python3 -B "$f/gluon-weak-check.py"
python3 -B "$f/elastic-check.py"
python3 -B "$f/gluon_fks.py" --index 12 --mg "$MG" --ufo "$UFO" --work "$w/gluon/1/12"
python3 -B "$f/elastic_run.py" --mg "$MG" --ufo "$UFO" --work "$w/elastic/1"
python3 -B "$f/elastic-report.py" "$w/elastic/1" --hosts "$dijet/integration" --output "$w/audit/elastic"
~~~

## Audit

Use a positive integer for each new run ID. Lay out each independent
calculation as MODE/RUN/INDEX. For the user runs, supply the directories
containing INDEX/inputs.json and INDEX/rates.tsv as written by the
corresponding survey. For a single generated project the host path can
be the project directory containing integration/rates.tsv. For example,

~~~sh
python3 -B "$f/report.py" neutral "$w/neutral" --hosts "$d" --output "$w/audit/neutral"
~~~

Select massive, quarks or gluon for the other indexed lists. Supply both user report
directories after --hosts when checking the massive list. Use a single
unambiguous set of host results per process. A newer incomplete native
run takes precedence over earlier runs. Keep pilots in a separate root.
The audit checks the actual compiled cut source, particle order, FKS
sectors, poles, soft tests, input parameters, seeds, iteration counts and
MadLoop status. It retains the signed total, the two host pulls and raw
sampling errors. A pull above three in magnitude triggers review. A
pull within three alone does not establish adequate precision. Inspect
the individual uncertainties and repeat low-statistics estimates.

Use --require-complete to fail unless every planned comparison in that
list was made without flags. No script extends a result to different
incident particles, an untested order or a fixed helicity. The checks
here cover only the stated beams, orders and measurements. See the [crossing census](../scattering/) and
[finite two-body checks](../finite-scattering/) for the separate tests.
