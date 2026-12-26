# Independent integration for distinguishable charged fermions

The physical list contains 12 charged-lepton reactions and 72 lepton
and quark reactions. Each pair of distinct species has all four beam
charge assignments. The 156 native runs consist of 84 electroweak
integrations including the Born term and 72 separate QCD corrections.
The reference adds the independent signed estimates and combines their
statistical errors in quadrature.

Use absolute paths to the local MG5_aMC 3.8.1 installation (`MG`) and
matching massive loop model (`UFO`). From the repository root,

~~~sh
driver="$PWD/tests/SM-1-loop-inventory/scattering/charged-fks/elastic_rate.py"
out="$PWD/tests/results/charged-transfer"
python3 -B "$driver" --channels
python3 -B "$driver" --list
for i in 0 1 14 15
do
  python3 -B "$driver" --index "$i" --mg "$MG" --ufo "$UFO" \
    --work "$out/native/1/$i" --exponent 13
done
python3 -B "$driver" --report --work "$out/native" --hosts "$hosts" \
  --output "$out/report"
~~~

Use a larger adaptive grid for the separate strong correction. With
a radiation veto its signed contribution can be large and sensitive to
the sampling of the collinear region. By default each QCD integration
uses 8,192 grid points and 262,144 production points per iteration.
The electroweak integration uses 2,048 and 32,768, respectively.
Use `--grid` or `--points` to override either value independently.
For an independent repeat choose a fresh `--seed` for each order. Keep
the cuts, masses and the assignment of the Born term unchanged.

The two lists give physical and native indices, respectively. The four
native indices in this example run both muon charges against an electron
and both orders for electron and up quark scattering. Use a fresh
numerical directory in place of `1` for a rerun. The report audits the
most recent run of each order. Point `hosts` at the root containing one
directory per exported calculation with `inputs.json` and `rates.tsv`.
Only the report reads the user results. Use `--require-complete` to
reject missing comparisons or statistical discrepancies exceeding three
combined standard errors.

Each private MG5_aMC export computes the specified physical beam
ordering directly. The local on-shell variation in `charged.f` uses
two-component products for the exchanged photon, Z and scalar terms.
It retains both chiralities, the mass term in the neutral exchange and
their full interference. The charged lepton and the other fermion have
independent charge flow. The incoming quark color average cancels the
final color sum. The driver checks the native Born and virtual averages,
the two final-state slots, the local Born weight before inserting the
variation, and the fixed-order inputs and scales.

The integrations share the private fixed-beam MG5_aMC adaptations in
`../../native-neutral`. All charged external fermions use their model
masses. The calculation uses no PDFs, zero widths, 500 GeV incident
energy and scale `MZ`. It requires two tags with `|cos(theta)| < 0.8`
in the tag-pair rest frame. The photon or gluon energy cannot exceed
10 GeV in the incident center-of-mass frame. The technical angular
strip can be varied with `--exponent` without changing the measurement.
Tests require all 20 pole comparisons and all four electroweak or
two QCD soft sectors, followed by a completed MINT survey. Keep the
raw logs. Large negative fixed-order corrections can occur with a
radiation veto and very light charged beams.

The same-charge identical-lepton cases use `identical.py` with the same
arguments in a separate output root. Its six entries are the particle
and antiparticle reactions for e, mu and tau. Before squaring, subtract
the contribution with exchanged fermions. MadFKS already includes the
single final-state 1/2. It merges the two equivalent final emitters, so
the audit requires three soft sectors while checking all four emission
poles and the full mapping of the two final particles.
