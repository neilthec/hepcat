# SM model sewing compared with ordinary construction

Each snapshot records two forced native HEPCAT constructors under the same
external particle ordering, signed validation seed, model inputs and worker
count. The pilot covers four-, five- and six-point amplitudes. Later snapshots
revisit specific cases after a change to the sewing algorithm. Compare times
and peak memory within a single snapshot, on the same node and case.

The follow-up study repeats all 388 four-point sewing constructions after changes
to numerator reduction and channel selection. It also includes independent
five- and six-point cases, a comparison of cut orderings, and a charged-current
family tested in CalcHEP and MadGraph. [Measurements and reproduction instructions](optimizations/README.md).

The [six-point massless-vector study](massless-vectors/README.md) follows the
charm-pair and four-gluon timeout through the choice of a common shift and
the simplification of a lower four-gluon factor. It records the residues,
construction times and independent checks of the resulting expressions.

## Complete four-point inventory

Both constructors passed all **388 labeled four-point states** on the same
v11 executable. Each amplitude passed 100,000 signed Feynman comparisons and
the native physical checks. The [case table](four-point/v11/cases.tsv) gives
the two results for every label, including each signed comparison's maximum
discrepancy. The [sector table](four-point/v11/sectors.tsv) gives the
distribution across each of the eight SM sectors.

Sewing was faster for 320 cases. The median speedup (ordinary construction
time divided by sewing time) was 3.18, with 10th and 90th percentiles of
0.530 and 10.81. The median peak resident memory ratio (sewing divided by
ordinary) was 1.000, with 10th and 90th percentiles of 0.943 and 1.002.
Sewing produced a lower complexity score in 93 cases, the same score in 111,
and a higher score in 184. Each pair ran with one worker on the same cluster
node. Percentiles use linear interpolation between paired observations.

The [v11 run record](four-point/v11/reproduction.json) identifies the executable
and cluster jobs. Both methods produced exactly the same complexity score for
every label as in the [independently measured v8 inventory](four-point/v8/sectors.tsv).
For the earlier development history, the
[cumulative case table](four-point/cases.tsv) records the 344 v3, 35 v7 and
nine v8 pairs that first gave full coverage. The [superseded results](four-point/superseded.tsv)
retain the earlier discrepancies and first failing seeds.

To reproduce the single-build sector table from the saved measurements:

```sh
python3 tests/benchmarks/sm-sewing-sectors.py \
  --from-cases tests/benchmarks/data/sm-model-sewing/four-point/v11/cases.tsv \
  --output tests/results/four-point-sector-check
```

To reproduce the construction-time and peak-memory histograms, run the
following command with Matplotlib installed. The dashed lines mark the
medians of the signed passing pairs.

```sh
python3 tests/benchmarks/plot-sm-sewing.py \
  tests/benchmarks/data/sm-model-sewing/four-point/v11/cases.tsv \
  tests/results/model-sewing-comparison/four-point/construction-speed-memory.png
```

## Four-, five- and six-point pilots

| Snapshot | Comparisons |
| --- | --- |
| v3 | All 14 pilot cases. Sewing passed 5 of 5 four-point, 2 of 5 five-point, and 3 of 4 six-point cases. The five-point four-W/Higgs case reached the time limit. The six-quark case failed signed validation. Four complete families also passed independent CalcHEP and MadGraph tests at 100,000 points each. |
| v4 | Repeated the opposite-helicity quark, two-gluon and Higgs case. The separately seeded four-helicity comparison passed both opposite-helicity cases and found signed mismatches for both equal-helicity cases. The other 13 entries in the original pilot manifest were unscheduled in this snapshot. |
| v5 | Compared all four labeled quark, two-gluon and Higgs helicity assignments again. The signed checks, the CalcHEP sum and all MadGraph helicities and their sum passed at 100,000 points each. The electron-positron, Z and two-Higgs case also passed signed, CalcHEP and MadGraph checks. The supplementary charged-vector/photon/Z controls still record failures in this snapshot. |
| v6 | The supplementary two-photon/W-pair, photon/Z/W-pair and mixed-helicity four-gluon cases passed the signed comparison after fitting the sewn expression to its physical residues. The four-W case still failed this check. |
| v7 | All five supplementary gauge controls passed the signed comparison, including four W bosons and two different four-gluon helicity assignments. At the recorded capture time the main pilot had 12 signed sewing passes and two pending runs, four W bosons with a Higgs and three quark pairs. The ordinary constructor remained unresolved for the three quark pairs. |
| v8 | All nine charged-fermion/W-pair families passed 100,000 signed points. Independent CalcHEP and MadGraph tests of the electron and bottom families passed at 100,000 points each. |
| v9 | Sewing produced the six-quark amplitude for three distinct flavors in 180.34 s, using 92.90 MB peak resident memory and 121 elementary trees. Its complexity was 128,235. It passed all 18 physical poles and 100,000 signed comparisons, including 12,963 nonzero points. Ordinary construction left the residues unresolved. |
| v10 | For four W bosons and a Higgs, sewing passed all 16 poles and 100,000 signed comparisons. Keeping each sewn tree's physical pole labels lowered the complexity to 15,080, compared with 25,641 for ordinary construction. Sewing took 51.30 s and used 69.40 MB peak resident memory, compared with 71.82 s and 71.29 MB for ordinary construction. The expanded cubic-vector expression also increased complexity for some four-point examples. The subsequent implementation restores the v8 representation at four points. The complete four-point comparison above uses the restored representation on v11. |
| v11 | All seven four-point vector controls recovered their v8 complexity scores, including 115 for four W bosons and 53 for two Z and two W bosons. Each passed 100,000 signed comparisons. Both five-point controls and the six-neutrino control also passed. |
| v12 | Forced sewing gives zero for five gluons with one negative helicity. There are no nonzero lower-point residues or elementary five-point contacts, and the negative energy bound excludes a local polynomial. The two-negative-helicity control gives a nonzero expression of complexity 6. Both used four workers for construction and validation. |

In the [five-gluon signed checks](v12/five-gluon-signed.tsv), the single-minus
reference gave tiny nonzero values at 11,830 of 100,000 points. All 11,830
were replayed at 160 bits. The largest absolute difference fell from
`1.09e-13` to `7.70e-50`. The relative difference against an exact zero is
one at either precision. The two-minus control agreed at 10,000 points,
including 1,196 nonzero evaluations, with maximum relative difference
`7.18e-17`. The [intrinsic checks](v12/five-gluon-checks.tsv) and
[run record](v12/reproduction.json) give the physical cuts, worker counts,
exact process orderings, and seeds.

For the six-quark case, v10 passed the same 100,000 signed points in the
table above. Construction took 175.33 s and 93.68 MB of peak resident
memory. Its complexity of 144,275 is higher than the 128,235 found on v9.
Both snapshots record the ordinary constructor's unresolved status. The
six-quark MadGraph comparison passed 100,000 points for each expression,
with a maximum relative difference of `6.19e-11`. The
[v9](v9/external.tsv) and [v10](v10/external.tsv) measurements retain the
individual discrepancies. The six-quark CalcHEP polarization sums also passed all 100,000 points
for both expressions at seed 961813. The largest relative discrepancy was
$7.06 \times 10^{-11}$ in each run.

For the four-W/Higgs case, MadGraph agreed at all 100,000 points. The
native-precision CalcHEP comparison exceeded the relative tolerance of
`1e-7` at 3,929 points. Repeating those same 3,929 inputs with a 113-bit
mantissa gave zero discrepancies above tolerance and a maximum relative
difference of `9.38e-12`. Both the [raw generator results](v10/external.tsv)
and the [precision replay](v10/pilot10-precision.json) are retained.

- `coverage.tsv` separates passes, failures, timeouts and unresolved or
  pending tests for each multiplicity. Its median time and memory ratios use
  only cases in which both forced methods passed.
- `measurements.tsv` gives the final status, complexity, elapsed construction
  time and peak resident memory in bytes. Construction time excludes model
  loading and final validation. The memory high-water mark includes the
  loaded models. The columns for the complete run also cover validation.
- `signed.tsv` records the native signed Feynman comparison, including the
  number of nonzero samples, maximum discrepancies, mismatch count and first
  failing seed when available. A successful signed comparison and all
  construction checks are required for a successful amplitude. A missing
  timing or unresolved amplitude has no successful measurement.
- `external.tsv` gives the separately evaluated polarization sum in CalcHEP,
  plus the fixed helicities of external massless vectors and their sum in
  MadGraph. With no external massless vectors, both MadGraph rows sum over
  the same spins. Each row
  identifies the number of points actually compared. External checks require
  a complete family of helicities.
- Files prefixed `gluon-higgs-`, `single-cut-`, `gauge-`, `mixed-` and `vector-` describe
  supplementary measurements. They use their own labels and remain separate
  from the main pilot counts. A table containing only its header records no
  completed measurements of that kind.
- `reproduction.json` identifies the frozen source, native binary, compiler,
  seeds and cluster jobs. The executable and input fingerprints in the timing
  rows identify the exact pair used in each comparison. The SHA-256 of each
  uncompressed source delta permits reconstruction of a snapshot tested
  between commits.

To rebuild a snapshot, use a clean checkout of its `source_commit`. From the
root of that checkout apply the corresponding source delta, when present:

```sh
gzip -dc /path/to/snapshot/source-delta.patch.gz | git apply -
```

Then build and run the [SM comparison driver](../../../SM-6-point/README.md)
with the recorded manifest, points, seed and worker count. The signed check
uses the separately supplied CalcHEP-format Feynman model. The external checks
require working CalcHEP, MadGraph and SPINAS installations.
