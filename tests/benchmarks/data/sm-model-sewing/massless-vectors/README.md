# Sewing across massless vector poles at six points

The test uses all-incoming labels, SM model 1 for the elementary interactions and model 2 for lower-point amplitudes. The QED controls use models 3 and 4, reading lower amplitudes through five points. Every signed comparison uses an independent Feynman calculation after construction. All production runs request the sewing method explicitly. [Signed measurements](signed.tsv) and [source revisions](reproduction.json).

## A charm pair and four gluons

For `c,C,G.-,G.-,G.+,G.-`, the original constructor at `d5ec93b` reached its 1,500 s limit while projecting the sewn expression onto its physical poles. This was the last stage before the timeout. The independent numerical comparison had yet to start. [Previous measurement](../optimizations/hard-six-point.tsv).

The construction uses 192 labeled elementary color trees. Six disjoint charm cuts account for 72 trees. Each of the three gluon cuts 123, 124 and 126 accounts for another 27, with one nonzero helicity product per cut. Cut 125 has 12 trees. Its complementary gluons 346 all have negative helicity, and its four-gluon factor vanishes. The remaining 27 trees have no three-against-three cut. The alternating assignment `c,C,G.+,G.-,G.+,G.-` has 232 trees, with 116 in four groups of 29 for gluon exchange, 82 on charm cuts and 34 without a balanced cut.

On the first assignment, the initial seed passed seven physical-pole checks out of 25. These included the six charm cuts and the vanishing cut 125. Sewing the three nonzero gluon products supplied the missing three-against-three residues. All ten balanced cuts then agreed. The fifteen two-particle cuts still failed, as did the spurious-pole and fixed-angle checks. Changing how the four-gluon factor was written reduced the number of leaves from 100,400 to 91,519, preserving the same ten successful residues. [Diagnostics of the intermediate expressions](seed-audit.tsv) and [individual checks](seed-checks.tsv).

The successful construction shifts the square spinor of leg 3 and the angle spinor of leg 5. It sums the 13 moving products from the complete signed lower amplitudes and checks the resulting expression on every physical channel, including those that stay fixed under the shift. It also checks reference independence, cancellation of spurious poles and the fixed-angle bound of `E^-2`. The construction clock starts when the constructor is called and stops at the beginning of validation. Peak resident memory includes loading the model. The tables give memory in bytes, and MB denotes 1,000,000 bytes.

## The four-gluon factor and the cost of checking residues

For `c,C,G.-,G.-,G.+,G.-` the first shifted sum scored 1,472,542, with 78,993 leaves. The four-gluon simplification replaces a lower product before carrying out the shift. The result scores 26,566, with 71,052 leaves. This is a 98.2% drop in the score and a 10.1% drop in the leaf count. The complexity score weights the expanded algebraic expression. The leaf count measures the stored form.

| Version and change | Cores | Construction time (s) | Peak memory (MB) |
| --- | ---: | ---: | ---: |
| Initial shifted sum (p3) | 4 | 145.61 | 92.96 |
| Reduced four-gluon factor (p4) | 4 | 135.63 | 107.89 |
| Same expression with shared kinematics for the color checks (p6) | 4 | 56.91 | 107.49 |
| Reduced four-gluon factor (p4) | 1 | 266.79 | 76.23 |
| Same expression with shared kinematics for the color checks (p6) | 1 | 79.41 | 69.71 |

The one-core runs used the same node and 1,500 s limit as the original projection. Sharing the kinematics across color projections reduced construction time by 70% on that node. These profiles stopped at the validation boundary, after the constructor had checked its candidate. The four-core runs used a second node. The [profile table](profiles.tsv) contains the expression hashes for matching those measurements to signed comparisons.

The full four-core p4 and p6 runs produced byte-identical expressions and validation reports. Each report contains 15,000 physical-pole samples over 25 pole labels, 25 independent color projections, and 100,000 signed comparisons, of which 24,136 were nonzero. There were zero mismatches and zero precision replays. The maximum relative discrepancy was 2.54 × 10⁻¹⁴. With validation included the elapsed time fell from 466.78 to 207.62 s. The process peak grew from 121.07 to 127.53 MB.

The [independent MadGraph comparison](madgraph.tsv) held the gluon helicities fixed at `--+-` and summed over the charm spins and colors. At 100,000 phase-space points with seed 961813 and all widths set to zero, the p4 expression agreed at every point. The maximum relative discrepancy was 3.96 × 10⁻¹¹. The unchanged expression hash links this test to p6. A complete polarization sum and a CalcHEP comparison require all 16 gluon assignments and remain outside this check.

## Alternating gluon helicities

For `c,C,G.+,G.-,G.+,G.-`, the constructor retained 14 moving products. The validated expression has **complexity 46,390,878** and 139,074 leaves. The large difference between these two measures comes mainly from one product. After collecting its factors, the thirteenth product multiplies 508 monomials by 4,162. The fourteenth multiplies 508 by 317. Collecting all fourteen products gives 1,506,234 distinct monomials with nonzero coefficients. The score also counts branches from momentum sums and weights each numerator momentum.

The p5 expression passed all 25 physical-pole checks and all 100,000 signed comparisons, including 24,135 nonzero samples. The maximum relative discrepancy was 3.97 × 10⁻¹³, with no precision replays. On four cores, construction took 273.96 s at a peak of 119.13 MB. The complete run took 866.60 s at a peak of 139.64 MB. The p6 construction profile on the same node produced a byte-identical expression in 83.67 s at a peak of 125.46 MB. Only p5 ran the complete signed comparison for this pair of revisions.

### Computing the score without storing the full expansion

The early trials p3 and p4 stopped at the size check. Revision p5 saved the signed result and reported the score as unavailable. Raising the monomial limit from 131,072 to 524,288 still left too little room for the largest product. We retained the original entries in [the signed run table](signed.tsv) and [replayed the same saved expressions](score-replay.tsv). The expression hashes match those in the signed runs.

The scorer can now merge sorted rows of products across all summands, adding their rational coefficients exactly before counting any surviving monomial. It partitions the factors starting with the widest sum. This keeps the large sum separate when the other factors together form a smaller polynomial. The scoring rule and the saved amplitude are unchanged.

| Scoring the alternating expression on one CPU | Exact score | Scoring time (s) | Peak memory (MB) |
| --- | ---: | ---: | ---: |
| Full expansion with a raised limit | 46,390,878 | 56.36 | 1,326.2 |
| Merged products, widest factors first | 46,390,878 | 3.80 | 31.4 |

These two runs used the same program and compute node. The timer covers scoring alone. Peak resident memory covers the entire replay, including the expression round trip. The reference run allowed 3,145,728 terms and 16,000,000 products. The streaming run used the usual limits of 131,072 terms in memory and 4,000,000 products. Three additional replays of each saved expression returned 46,390,878 for `+-+-` and 26,566 for `--+-` every time.

To reproduce the alternating case, run the command below with the build described in [Reproduction](#reproduction). The driver records the score in `construction.txt` after the signed comparison. To score an existing native expression, read the text from `amplitude.expr` into `hepcat::amp_expression` with the original external masses and call `amp.complexity()`.

```sh
tests/results/null-build/hepcat-sm-six-point . tests/results/null-charm-alternating 100000 863795 4 --method sewing c C G.+ G.- G.+ G.-
```

### A smaller expression for the same helicities

There is a second way to obtain the alternating amplitude. Construct `c,C,G.+,G.-,G.-,G.+` and interchange gluons 5 and 6 everywhere, including in the color tensors. Bose symmetry gives the desired ordering with a plus sign. The two constructions have different factorizations. The relabeled result scores **12,683,698**, a 72.7% reduction. Its stored size drops by only 4.7%, from 139,074 to 132,474 leaves. The score measures the weighted expansion, so the change in score alone does not predict a numerical speedup.

For a replay, use the source ordering above with the same build and SM models. With `a` the algebra and `root` the parsed source expression, the only transformation is

```cpp
std::vector<hepcat::Id> slots;
for (int i : {1, 2, 3, 4, 6, 5}) slots.push_back(a.integer(i));
auto result = hepcat::model_detail::relabel_external(a, root, slots);
```

Applying the exchange twice recovers the original expression after sorting the arguments of commutative sums and products. In the target ordering, job 51676 passed all 25 physical poles (14,400 samples), spurious-pole cancellation, the fixed-angle high-energy bound and the reference check. The independent signed comparison at seed 863795 passed 100,000 points with 24,135 nonzero values, no precision replays and a maximum relative difference of 4.50 × 10⁻¹³. This test used a separate candidate and left the directly constructed expression in the family run.

### Direct construction and automatic exchange

A fresh construction at seed 863795 now reaches **12,683,698** directly. The four-point reduction already shortens the shifted sum, so the constructor skips the exchange. The older 46,390,878 score belongs to the saved expression in the original run.

To exercise the fallback separately, we suppressed the four-point reduction on the first ordering in a test build. We also cleared the alternative's reduction flag to check that the choice depended on the expression itself. The constructor kept the two shifted legs fixed, exchanged the other gluons, restored the original labels and checked the result on the original cuts. The two tests gave

| Construction | Complexity | Leaves | Signed points | Mismatches | Maximum relative difference |
| --- | ---: | ---: | ---: | ---: | ---: |
| Direct, `+FourPointReduction` | 12,683,698 | 132,133 | 100,000 | 0 | 3.97 × 10⁻¹³ |
| Controlled retry, `+BoseExchange` | 12,683,698 | 132,474 | 10,000 | 0 | 2.51 × 10⁻¹⁴ |

Both passed all 25 physical poles, the spurious-pole and reference checks and the high-energy bound. The exchange took another 16.13 seconds in the controlled run. Its expression was byte-for-byte identical to the one tested at 100,000 points in job 51676.

## All sixteen gluon helicity assignments for a charm pair

The [four-gluon results](charm-helicities.tsv) give the score and expression hash for each directly constructed assignment. The signed comparison passed 100,000 points per assignment, with 386,175 nonzero values across the 1,600,000 comparisons. The largest relative difference was 9.08 × 10⁻¹³. None required a precision replay. Two assignments share a seed, so the comparison count includes repeated phase-space points.

The rows labeled `continuation-sewing` used `570d9d6`. The `+-+-` row uses the original p5 expression with its independently replayed score. The `+---` row used the corrected residue check in `5f595de`. At the original failing sample, a second denominator vanished on the charm pole in legs 2 and 4. It was nonzero at another point on the same branch with the same masses and couplings. The validator now detects this coincidence before accepting a Laurent coefficient and takes a replacement sample. The rerun at seed 863788 passed all 25 physical poles.

## A quark-pair control with two photons

For `u,U,A.+,A.-,d,D`, the direct shifted sum and the earlier projection both passed the same 100,000 signed points, including 18,679 nonzero samples. Neither needed a precision replay. The maximum relative discrepancies were 4.52 × 10⁻¹⁵ and 4.44 × 10⁻¹⁵, respectively.

| Construction on one core | Complexity | Leaves | Construction time (s) | Peak memory (MB) |
| --- | ---: | ---: | ---: | ---: |
| Original projection | 239,338 | 135,730 | 122.77 | 106.91 |
| Shifted sum tried first | 472,291 | 347,144 | 75.89 | 107.02 |
| Projection restored as first choice (p4) | 239,338 | 135,730 | 109.80 | 108.61 |
| Projection with shared color kinematics (p6) | 239,338 | 135,730 | 109.11 | 108.41 |

The time saved on the shifted sum came with nearly twice the complexity and more than twice the expression size. This motivated keeping pole projection ahead of the shifted continuation for mixed matter currents. Each row used the same compute node and validation seed.

## Other controls

The native comparison covered `b,B,G.+,G.-` and `U,d,G.+,t,B` at scores 20 and 152, respectively. The six-point SM control `e,E,A.+,A.-,m,M` scored 58,152. In QED the scores were 9,488 for `e,E,E,e,A.+,A.-` and 3,168 for `e,E,e,E,e,E`. Both four-fermion, two-photon examples required reopening the lower blocks and using the elementary continuation. The six-fermion example retained its nine lower products. Its balanced cuts carry fermion exchange. Each of these checks used 100,000 signed points.

Only the directory-dependent native model scope differs across the runs for the two QED controls. Replacing each string matching `native-[0-9a-f]{32}` with `native-SCOPE` gives byte-identical formulas and signed validation reports for each control across the baseline and p3, p4 and p6. [Raw and normalized hashes](qed-scope-check.tsv). All 13 [native regression tests](regression-p6.txt) passed.

## Reproduction

The baseline is `d5ec93b`. The two direct-product diagnostic trials p1 and p2 add the massless-vector products and then simplify their four-gluon factors. The trial p3 uses a common shift. The trial p4 adds the reduced lower factor to that sum and changes the order of the alternatives for mixed matter currents. Revision p5 (`a87cae0`) guards the size check on large products. Revision p6 (`3b306de`) shares physical-pole kinematics across color projections. The diagnostic tables distinguish rejected intermediate expressions from completed signed amplitudes. The [stage log](seed-stages.tsv) reports cumulative seconds and high-water resident memory for those instrumented trials.

From the checkout root, build the native driver and select a fresh output directory for each run.

```sh
cmake -S tests/SM-6-point -B tests/results/null-build -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/null-build --target hepcat-sm-six-point --parallel 4
tests/results/null-build/hepcat-sm-six-point . tests/results/null-charm 100000 863794 4 --method sewing c C G.- G.- G.+ G.-
```

The stopped profiles record the expression hash at the boundary before the Feynman comparison. Only the separate, completed validation runs count as signed tests. The comparison of construction times uses one measurement per case and revision. No unmeasured runtime is assigned to a timed-out run.
