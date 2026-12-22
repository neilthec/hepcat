# Incoming gluons at NLO in model 1

The 30 quark-pair channels have a tagged massive pair in the final
state. The other gluon channel has two or more gluon jets. The rates
are signed partonic coefficients at fixed incident energy, with no PDFs.
The gluon collinear subtraction uses $\overline{\rm MS}$ at
$\mu_F=\mu_R=M_Z$. All six quark masses are nonzero. The virtual
interference includes all six flavors. The pole term for massless
splittings has no massless quark flavors.

Use the [binary128 build](../../Documentation/Source/SM-one-loop-catalog.md#build-and-inspect)
in `$b`, a matching SPINAS checkout, CalcHEP in `$CH`, MG5_aMC 3.8.1
in `$MG` and its [electroweak UFO](sm-loop-madloop/README.md#running-the-test)
in `$UFO`. Use absolute paths without spaces, Python 3.9 or newer with
NumPy and mpmath, and GNU Fortran. Start from the HEPCAT root and
choose fresh directories for each run.

## A massive quark pair

For $g\gamma\to t\bar t$ use $Q=\sqrt{s}=500$ GeV. Accept
$|\cos\theta|<0.8$ for the top direction in the pair rest frame, with
the original axes transported by a rotation-free boost. Veto photons
and gluons with $2 E_5/Q>0.04$ in the incident CM.

~~~sh
d=tests/results/gluon-top
"$b/hepcat-loop" models G A t T --spinas "$d"
python3 -B "$d/run_hosts.py" --build "$b" --spinas ../spinas \
  --calchep "$CH" --madgraph "$MG" --native-ufo "$UFO" \
  --roots 500 --cut .8 --radiation-fraction .04 --radiation-samples 32 \
  --points 20 --iterations 3 --seed 8411 \
  --reference-points 16 --reference-samples 64
~~~

The two integrations of the HEPCAT weights appear in
`integration/rates.tsv`. The separate MadGraph and MadLoop calculation
writes `integration/native/rates.tsv`. Read `integration/native/points.tsv`
for the event-by-event checks and `integration/native/comparison.tsv` for
differences in pb and units of the combined statistical error.
The comparison uses independent matrix elements and the same observable.
It does not run the default inclusive MadFKS calculation.

Use `python3 -B tests/checks/sm-gluon-madloop-mc.py --list` to list
the incident fields, first tagged field and MadLoop project for
$g\gamma$, $gZ$, $gh$, $gg$ and $W^\pm g$. The HEPCAT constructor takes
all fields incoming. The numerical process is in `integration.json`.
For $W^-g$, the first tagged particle is the up-type antiquark.
To repeat only the independent calculation, use the two steps below.

~~~sh
python3 -B tests/checks/sm-gluon-madloop-mc.py \
  --channel GA --field t --energy 500 --cut .8 --seed 290187 --points 16 \
  --mg "$MG" --ufo "$UFO" --output "$d/virtual"
python3 -B tests/checks/sm-radiation-reference.py \
  --inputs "$d/integration/inputs.json" --virtual "$d/virtual/virtual.csv" \
  --mg "$MG" --ufo "$UFO" --output "$d/reference" --samples 64 --seed 87631
~~~

For the separate seeds above a local check gave the following results.
The integration errors describe sampling alone.

| Integration | pb |
|---|---:|
| SPINAS in n_calchep | $2.939\pm0.027$ |
| SPINAS in MadEvent | $2.824\pm0.181$ |
| MadLoop and MadGraph | $2.902\pm0.034$ |

The largest normalized discrepancy among 16 virtual events and
12 real checks was $9.5\,10^{-14}$. The [MadLoop projection](gluon-quark-madloop/README.md)
retains the two coupling orders, both QCD poles and the full color
correlations. The [independent reference](sm_gluon_reference.py)
also evaluates the four-point MadGraph tree at the reduced incident
energy. The standalone quark-pair real and reduced trees use binary128
with on-shell momenta reconstructed from the model card masses and the
original directions. This is important when a low-energy photon lies
close to a light charged particle.

For each massless incident gluon $i$, put $x=2E_5/Q$,
$z=1-E_5/E_i$, $y_i=(1-\widehat p_i\cdot\widehat p_5)/2$ and
$Q'=Q\sqrt{1-x}$. At fixed pair angle, write $B(Q)$ for the averaged
Born square and $J=(|\mathbf p'_3|/Q')/(|\mathbf p_3|/Q)$ in the
respective pair frames. With $dx/x$ and a normalized solid angle,
remove the soft limit of $J E_5^2 |M_5|^2/(4\pi^2)$, then subtract
$\Delta_i/y_i$ for each such beam, where

$$
\Delta_i=\frac{3\alpha_s}{\pi}\left[
  \left(1+(1-z)^2(1+1/z^2)\right)J B(Q')-B(Q)
\right].
$$

The final term removes the overlap with the soft subtraction. Four
azimuths spaced by $\pi/2$ cancel the spin dependence of the singular
splitting term. The finite beam contribution is
$\Delta_i\log(4E_5^2/\mu_F^2)$. The double and single poles cancel at
each two-body angle after adding the soft and beam integrals.
To check the finite part of a mixed massless and massive soft dipole
directly in the angular variables, including the azimuthal dependence
of the continued measure, run
`python3 -B tests/checks/gluon-quark-madloop/soft_slope.py`.
The photon correction uses only massive radiators. The [boson
checks](sm-boson-madloop-mc.md) explain the sampling error of the
angular integral. A bare, very light quark and a tight energy veto
generate large logarithms. A negative fixed-order sum in that regime
cannot be interpreted as a positive event probability.

## Gluon jets

~~~sh
d=tests/results/gluon-jets
"$b/hepcat-loop" models G G G G --spinas "$d"
python3 -B "$d/run_hosts.py" --build "$b" --spinas ../spinas \
  --calchep "$CH" --madgraph "$MG" --native-ufo "$UFO" \
  --roots 500 --cut .8 --jet-radius .4 --jet-draws 1048576 \
  --soft-slicing .001 --collinear-slicing .000001 \
  --points 20 --iterations 3 --seed 8411 --reference-points 32
~~~

With $c=0.8$ require two anti-$k_T$ gluon jets of radius 0.4 with
$p_T>Q\sqrt{1-c^2}/2$. This selection agrees with $|\cos\theta|<c$
at Born level. The benchmark excludes massive quark final states.
A physical hadronic prediction would also require PDFs, other
partonic channels and a suitable inclusive jet definition.

The [four-gluon check](gluon-elastic-madloop/compare.py) matches the
[MadLoop interference](gluon-elastic-madloop/README.md) to the host at
each angle. It also checks the independent MadGraph $gg\to ggg$
matrix element against the two conjugate [Parke and Taylor amplitudes](https://doi.org/10.1103/PhysRevLett.56.2459)
at each accepted point. The two integrations use the same
[two-cutoff subtraction](https://arxiv.org/abs/hep-ph/0102128)
and independent samples of the resolved region. The reported error
includes the statistical error of the resolved term. Vary both slicing
parameters with the collinear cutoff well below the soft one to check
the separate finite-slicing uncertainty. The projection of this resolved
integral onto the Born angular distribution preserves only the total rate.

To repeat the independent calculation after building the local host, use

~~~sh
python3 -B tests/checks/gluon-elastic-madloop/compare.py \
  --inputs "$d/integration/inputs.json" --output "$d/jet-check" \
  --mg "$MG" --ufo "$UFO" --points 32 --seed 27364
~~~

`events.csv` lists the host coefficients at the independent angles.
`averaged.csv` contains the matched MadLoop coefficients.
`diagnostics.json` includes both sampling errors, accepted-event count
and peak discrepancies. One resolved integral serves all angles, so
`real_per_angle` is the total draws divided by the number of angles.
For a quick check against the three saved angles for all 31 channels use

~~~sh
python3 -B tests/checks/sm-gluon-jets.py --build "$b" --spinas ../spinas --full
~~~
