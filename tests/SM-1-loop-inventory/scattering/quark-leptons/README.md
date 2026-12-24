# Direct quark annihilation to leptons

The [channel list](order.py) takes each massive quark and antiquark
in the beam and each of the six lepton species in the final state.
The four MadLoop projects pair the up or down sector with charged
or neutral leptons. A change of flavor permutes each full doublet
and its mass and Yukawa entries together. It keeps every quark and
lepton flavor in closed loops. CKM mixing and the widths vanish.

## Direct MadLoop comparisons

Set `MG5` and `UFO` as in the [independent reference setup](../inverse.md#independent-phase-space-points).
Set `PROBE` to the [point client](../../../checks/sm-quark-leptons.cpp)
linked against the HEPCAT C++ library. Run from the repository root
in a new results directory.

~~~sh
d="$PWD/tests/SM-1-loop-inventory/scattering/quark-leptons"
out="$PWD/tests/results/quark-leptons"
mkdir -p "$out"
(cd "$out" && python3 -B "$d/madloop.py" "$MG5" "$UFO")
for i in 0 1 2 3
do
  python3 -B "$d/compare.py" "$PROBE" models "$out" "$i" "$out/check-$i"
done
python3 -B "$d/test_order.py"
~~~

Pass `--index 0` to `madloop.py` for just the nine up-sector
charged-lepton channels. The CSV columns are specified in
[order.py](order.py). The two points have
$(\sqrt{s},\cos\theta)=(500\ {\rm GeV},0.4)$ and
$(800\ {\rm GeV},-0.27)$, each evaluated at $M_Z$ and $2M_Z$.
They compare the Born square and both components of
$2\mathcal M_0^*\mathcal M_1$ at the single pole and finite order,
separately for the electroweak and strong corrections. The direct
[local variations](terms.py) supply the matching on-shell input
prescription. The real and imaginary parts of the soft poles and
the change of scale provide independent controls.

The initial color average is included in every row. The quark pair
has a single singlet current, so the factor is $3/9$. The blank
helicity rows sum only physical spin states and average over the
four incident spins. Each comparison requires every fixed-spin
projection and verifies the average again from the spin rows.

For the exported user calculation, `run_hosts.py --native-ufo`
invokes [virtual.py](virtual.py) on the requested angular survey.
A shared sampling and subtraction check has different correlations
from the [separate native MadFKS integration](native.md). Both
tests keep the incident quark masses and use fixed partons without
proton PDFs.
