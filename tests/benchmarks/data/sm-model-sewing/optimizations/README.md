# Model sewing before and after the spinor and channel optimizations

The comparison uses one CPU per amplitude. The baseline is `a4593ff` and the final constructor is `5f08489`. Both read Standard Model 1 for the elementary interactions and model 2 for lower amplitudes. Each four-point helicity label used the same case, input parameters, seed and compute node for the two versions. Construction timing ends before independent Feynman validation. Peak resident memory includes loading the models. Complete elapsed time includes the signed validation.

## Four-point results

All 388 labels passed the signed Feynman comparison at 100,000 phase-space points per expression in both versions. The final score decreased for 107 expressions and stayed the same for 281. The median final/baseline construction time was 1.009 and the median construction peak memory ratio was 1.002. Ten percent of the time ratios lay below 0.887 and ten percent above 1.045. The median ratio for complete elapsed time, including the signed test, was 1.000. These measurements support a gain in compactness. Individual processes differ considerably in construction time. [All 388 comparisons](four-point.tsv) and [summary statistics](four-point-summary.tsv).

The earlier v11 comparison identified 124 labels for which sewing constructed the expression faster than ordinary construction but had a strictly higher score. On these same labels, the new sewing score decreased for 15 and stayed the same for 109. Compared with the archived v11 ordinary expression, nine new sewing expressions are simpler, six tie and 109 remain larger. The median construction time ratio within this group was 1.012 and its 90th percentile was 2.968. The table flags every member of the group. [Original v11 evidence](../four-point/v11/cases.tsv).

| All-incoming legs | Sewing score before | Sewing score after | Current ordinary score | Construction seconds before / after | Peak MB before / after |
|---|---:|---:|---:|---:|---:|
| `b,B,A.+,A.+` | 30 | 1 | 1 | 0.033 / 0.019 | 40.78 / 40.84 |
| `b,B,G.+,G.+` | 44 | 2 | 2 | 0.084 / 0.075 | 40.78 / 40.84 |
| `b,B,G.+,G.-` | 52 | 20 | 20 | 0.065 / 0.063 | 40.78 / 40.84 |
| `e,E,l,L` | 24 | 16 | 16 | 0.059 / 0.312 | 40.80 / 44.40 |
| `e,E,W+,W-` | 62 | 38 | 40 | 0.201 / 0.612 | 41.11 / 46.03 |
| `e,E,u,U` | 28 | 16 | 97 | 0.067 / 0.070 | 40.80 / 40.87 |

The ordinary scores in the examples were recomputed on the final executable and signed at 100,000 points. The ordinary reference for the full 388-label catalog comes from v11. [Current ordinary controls](current-ordinary.tsv).

## Sharing lower channel plans

A separate executable changed only the reuse of lower channel plans. Six cases were measured on matched nodes before and after that change, with 100,000 signed points each. Their scores were identical. The median construction time ratio was 0.982 and the median peak resident memory ratio was 1.000. Within construction, the sewing stage had a median time ratio of 0.963. [Plan-sharing control measurements](shared-channel-plans.tsv).

## Five-point cut ordering

The planner predicted a changed lower-block cover for 1,085 of the 1,586 labeled five-point amplitudes. We selected 16 from the affected sectors by a fixed hash of the external labels before running their constructors. Both orderings passed 10,000 signed points each in all 16 cases. Fifteen work-ranked trials returned to the original order. One changed the score, from 236 to 152. Trying the new order first throughout increased median construction time by 15.3%. [Ordering experiment](alternate-order-screen.tsv).

In the successful `U,d,G.+,t,B` case, the original four fermion cuts each covered one tree. Sewing the two complete charged-vector blocks on legs 12 and 45 covered all four trees. Each new block used the exchanged vector through spinor endpoints. For the negative-helicity gluon, the lower rows also contained explicit momentum insertions and momentum products involving that vector. The six additional gluon labels and two photon controls were selected after seeing the first improvement. [Exploratory comparison](exploratory-analogues.tsv).

The final constructor was then run on all twelve labels with that four-tree topology and both photon controls. Every expression passed 100,000 signed points before and after. All six favorable forms decreased from 234 or 236 to 152, with median construction time ratio 0.589 and resident memory ratio 0.971. The six opposite-helicity cases retained their scores, with corresponding medians 0.994 and 1.003. Both photon controls retained the original cover. The final exported `U,d,G,t,B` family also passed 100,000 CalcHEP polarization sums and 100,000 MadGraph comparisons per gluon helicity and for the polarization sum, with widths zero. [Whole-family confirmation](charged-current-confirmation.tsv) and [independent engine results](external-charged-current.tsv).

Trying a second order also has a cost when both covers require completion. On the same node, `e,E,Z,h,h` took 1.40 s before and 1.66 s after, with peak memory of 42.81 and 42.89 MB and score 1,748 in both cases. The `W+,W-,W+,W-,h` times were 47.58 and 51.99 s, with peak memory of 69.41 and 69.55 MB and score 15,080 in both cases. Each comparison passed all 100,000 signed points. [Completion controls](completion-controls.tsv).

## Held-out processes and reproduction

The separate sample of 16 external configurations was chosen by a fixed hash within particle sectors. It contains two four-point controls, eight five-point processes, and six six-point processes. One independent five-point example, `t,T,Z,G.-,G.-`, decreased from 418 to 358. The other seven retained their scores. For these eight five-point pairs the median final/baseline time and peak memory ratios were 1.005 and 1.002. Five of the six six-point processes passed 100,000 signed points with each final and baseline formula, retaining the same complexity. Their median ratios were 0.996 and 1.000. The `u,U,A.+,A.-,d,D` construction took 122.87 s before and 122.77 s after, with a complexity of 239,338 in both cases. The `Z,Z,Z,Z,h,h` times were 17.49 and 17.31 s, both at complexity 13,320. [Per-process signed results and resource use](preregistered-heldout.tsv).

The fresh Release build passed 11 native regressions, including the model tests, numerator reductions, generation and six-point QED checks. Clock and memory percentiles come from one run per process and version. Replicate timing measurements would be needed to resolve small changes on individual processes. [Regression results](regressions-final.txt).

The `c,C,G.-,G.-,G.+,G.-` configuration reached the projection of the sewn seed onto the physical channels. The baseline, the first combined trial and the final binary all exhausted the 1,500 s construction budget there, before the signed Feynman test could begin. Slurm recorded batch peaks of 400.76, 400.66 and 401.09 MB, respectively. Its elementary inventory has 192 labeled color topologies. Six disjoint charm cuts cover 72, leaving 120 explicit trees. Changing the order of those six cuts leaves the selected cover unchanged. [Last reported stages and scheduler memory](hard-six-point.tsv).

To reproduce a single row, use a fresh output directory for each process and commit. For example, the gluon-positive charged-current case has index 1456 in the five-point inventory and uses seed 863267.

```sh
cmake -S tests/SM-6-point -B tests/results/build-sm-benchmark -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/build-sm-benchmark --target hepcat-sm-six-point --parallel 2
tests/results/build-sm-benchmark/hepcat-sm-six-point . tests/results/charged-current 100000 863267 1 --method sewing U d G.+ t B
```

The spreadsheet-readable tables give memory in bytes and wall time in seconds. MB in the example table means 1,000,000 bytes. The compressed table contains signed residuals, sampling counts, input and signed-report hashes, routes and worker information for all benchmark arms. The reproduction record identifies the model inputs, compiler, binaries, trial source patches, seeds, time limits and cluster jobs. [All measurements](all-measurements.tsv.gz) and [reproduction record](reproduction.json).
