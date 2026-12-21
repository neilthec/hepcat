# Neutrino beams and a virtual gluon

Run [pairs.py](pairs.py) with `--neutrinos` in a separate empty
directory using the [same instructions](README.md). The two scales,
fermion masses and phase-space points are identical to the charged
lepton check. We export separate electron, muon and tau neutrino
beams, in each case using the up-type and down-type quark mass slots.
For example, one of the six exports uses

~~~text
import model loop_qcd_qed_sm-full
generate ve ve~ > b b~ QED=2 QCD=0 [virt=QCD]
~~~

Each export reports 1 Born, 1 loop, 1 rational and 4 UV diagrams.
Only the Z is exchanged. The full model gives a 16-entry helicity
table with initial-spin divisor four, even though only the incoming
$(-1,+1)$ helicity pair couples. We verify the 12 inactive entries
and the four-spin average against the independent unpolarized call.
We then remove the inactive entries and multiply that call by four
to get the physical sum with no incident spin average. The
[288 fixed spins](neutrino-helicity.csv) and
[72 sums](neutrino-averaged.csv) include all six quark flavors.

The [diagnostics](neutrino-diagnostics.csv) compare the matched run to
the [native spins](neutrino-native-helicity.csv) and
[native sums](neutrino-native-averaged.csv) and the intermediate
[shell spins](neutrino-shell-helicity.csv) and
[shell sums](neutrino-shell-averaged.csv). The generated `MP_REGLOG`
precision test agrees to $1.54\times10^{-15}$ across all 72 points.
The [independent two-component calculation](../pair-gluon-reference/neutrino.md)
gives 144 signed spin amplitudes at $M_Z$. Upon forming $6B^*V$ for
each spin, the maximum absolute discrepancy divided by the corresponding
summed Born result is $7.15\times10^{-7}$ or less with native inputs,
$2.98\times10^{-9}$ or less with restored invariants and
$1.08\times10^{-14}$ or less with both precision changes.
The 432 raw logs suffice for `--neutrinos --replay`.
