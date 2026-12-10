# SM model sewing compared with ordinary construction

Each snapshot records two forced native HEPCAT constructors under the same
external particle ordering, signed validation seed, model inputs and worker
count. The pilot covers four-, five- and six-point amplitudes. Later snapshots
revisit specific cases after a change to the sewing algorithm. Compare times
and peak memory within a single snapshot, on the same node and case.

| Snapshot | Comparisons |
| --- | --- |
| v3 | All 14 pilot cases. Sewing passed 5 of 5 four-point, 2 of 5 five-point, and 3 of 4 six-point cases. The five-point four-W/Higgs case reached the time limit. The six-quark case failed signed validation. Four complete families also passed independent CalcHEP and MadGraph tests at 100,000 points each. |
| v4 | Repeated the opposite-helicity quark, two-gluon and Higgs case. The separately seeded four-helicity comparison passed both opposite-helicity cases and found signed mismatches for both equal-helicity cases. The other 13 entries in the original pilot manifest were unscheduled in this snapshot. |
| v5 | Compared all four labeled quark, two-gluon and Higgs helicity assignments again. The signed checks, the CalcHEP sum and all MadGraph helicities and their sum passed at 100,000 points each. The electron-positron, Z and two-Higgs case also passed signed, CalcHEP and MadGraph checks. The supplementary charged-vector/photon/Z controls still record failures in this snapshot. |
| v6 | The supplementary two-photon/W-pair, photon/Z/W-pair and mixed-helicity four-gluon cases passed the signed comparison after fitting the sewn expression to its physical residues. The four-W case still failed this check. |
| v7 | All five supplementary gauge controls passed the signed comparison, including four W bosons and two different four-gluon helicity assignments. At the recorded capture time the main pilot had 12 signed sewing passes and two pending runs, four W bosons with a Higgs and three quark pairs. The ordinary constructor remained unresolved for the three quark pairs. |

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
  plus the fixed external helicities and their sum in MadGraph. Each row
  identifies the number of points actually compared. External checks require
  a complete family of helicities.
- Files prefixed `gluon-higgs-`, `single-cut-` and `gauge-` describe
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
