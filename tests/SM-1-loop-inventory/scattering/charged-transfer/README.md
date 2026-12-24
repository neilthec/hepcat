# Elastic transfer with a charged lepton beam

The probes check the 84 reactions of [charged_channels.py](../charged-fks/charged_channels.py)
and the six same-charge lepton reactions separately. Each project has
the physical initial and final particles in the indicated order. Neither
charge conjugation nor crossing of the squared amplitude supplies a point.

Use the paths to MG5, its massive UFO and the two binary128 COLLIER
libraries from the [inverse checks](../inverse.md#independent-phase-space-points).
Start from the HEPCAT root with an empty scratch directory.

~~~sh
d="$PWD/tests/SM-1-loop-inventory/scattering/charged-transfer"
out="$PWD/tests/results/charged-transfers"
mkdir -p "$out/ml"
for i in {0..13}
do
    mkdir -p "$out/signed/$i"
    python3 -B "$d/signed.py" "$LIBS" "$out/signed/$i/reference.csv" --slot "$i"
done
(cd "$out/ml" && python3 -B "$d/madloop.py" "$MG5" "$UFO")
python3 -B "$d/merge.py" "$out/ml" "$out/signed" "$out/different"
mkdir -p "$out/identical-ml"
(cd "$out/identical-ml" && python3 -B "$d/madloop.py" "$MG5" "$UFO" --identical)
python3 -B "$d/merge.py" "$out/identical-ml" "$out/signed" "$out/same" --slots 12 13
~~~

The signed Feynman check uses two loop routings, two transverse bases,
two physical points and two scales. It checks real Born coefficients, UV
cancellation, complex soft poles and the change of the finite terms with
scale. In the identical cases each spin component includes the relative
minus sign between the two final-state orderings. The amplitude and
interference tables do not include the final-state symmetry divisor.

MadLoop projects the complete fixed-helicity interference and its imaginary
part. For the lepton-quark reactions the fixed-spin values retain the
incoming quark color average, so the color multiplicity cancels. Check that
both coupling orders have the same Born term before combining the loop
corrections. The spin-average divisor is four. If a single loop group has
a W03 warning, keep the raw log and run a second quadruple CutTools reduction.
Both results must pass the status and spin-sum tests and agree within
$10^{-12}$ of the averaged Born. The independent signed comparison
remains required.

For parallel execution generate once with `--generate-only`. From a
separate work directory for each project, link the generated `MG`,
`chargedN` and `chargedN.log`, then use `--generated --index N`.
For the identical projects add `--identical` during generation and
use indices 20 and 21. The merger accepts the resulting `chargedN.csv`
files in `ml/work-N/` or immediately under `ml/`. The option `--reuse`
reruns built probes and `--replay` requires complete raw logs.
The independent integrated check uses [native MadFKS](../charged-fks/).
