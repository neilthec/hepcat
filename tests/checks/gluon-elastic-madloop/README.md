# Gluon elastic scattering in MadLoop

[The driver](four_gluons.py) runs MG5_aMC 3.8.1 for
`generate g g > g g QCD=2 QED=0 [virt=QCD]` with all six
quark masses from [model 1](../../../models/vars1.mdl). The points
are $(\sqrt{s},\cos\theta)=(300,0.3),(500,-0.4),(800,0.27)$
in GeV and $\mu=M_Z$, zero widths. The first beam points along z,
and the first outgoing gluon has positive x momentum.

The [48 projections](helicity.csv) give the color sum of $|B|^2$
and the real and imaginary parts of $2 B^* V$ for the double pole,
single pole and finite coefficient. We use twice-helicities.
The [three averages](averaged.csv) divide by the two initial spin
and color multiplicities. No identical-particle phase space factor
is included in these matrix elements. These are virtual corrections.
If the Born vector vanishes the interference cannot test the finite
one-loop amplitude itself. Compare the separate [signed calculation](../four-gluon-reference/)
for those spin and color projections.

[The probe](../neutrino-boson-madloop/virtual.py) uses quadruple
CutTools integrands. We undo the initial color average and final
symmetry factor in the fixed-spin output. [The imaginary
projection](../quark-pair-madloop/capture.py) is captured before
these divisions. The [subtraction table](subtractions.csv) retains
the raw interference, local subtractions and massive rational term.

## Color and tree checks

Our generator normalization is $\operatorname{tr}(T^a T^b)=
\delta^{ab}/2$. In the two color tensors $f^{abx}f^{cdx}$ and
$f^{acx}f^{bdx}$ the metric has diagonal 72 and off-diagonal 36.
For pairs 12, 13 and 14 the matrices of $T_i\cdot T_j$ are

$$
 -54\begin{pmatrix}2&1\\1&1\end{pmatrix},\qquad
 -54\begin{pmatrix}1&1\\1&2\end{pmatrix},\qquad
 -54\begin{pmatrix}1&0\\0&1\end{pmatrix}.
$$

The complementary pairs have the same matrices. [The controls](checks.csv)
test the tree, both pole coefficients and the Ward identity of
the independent Born term. For normalization the spin and color
average at tree level is
$\frac92g_s^4(3-tu/s^2-us/t^2-st/u^2)$.

## Gluon poles and conventions

We use real mass poles and $g_s=1.117$ with six active flavors in
$\overline{\rm MS}$. Every quark mass is nonzero. For
$a_s=g_s^2/(16\pi^2)$ the local amplitude variation contains
$\delta g_s/g_s=-7a_s\Delta_{\rm UV}/2$ per power of the coupling
and

$$
 \frac{\delta Z_G}{2}
 =-\frac{a_s}3\sum_{q=1}^6
 \left[\Delta_{\rm UV}+\log\frac{\mu^2}{m_q^2}\right]
$$

per external gluon. The massless contribution to the on-shell
two-point integral is scaleless. For the double and single poles
of $2 B^* V$ the unresolved quark count is zero. Each external gluon
therefore contributes $-6a_s$ and $-11a_s$ respectively times the
Born square. For the single pole, also include $-2a_s C_F$ per
massive external quark and the following color correlations,

$$
 4a_s\sum_{i<j} \langle B | T_i\cdot T_j | B\rangle L_{ij}.
$$

With the physical momenta future directed and incident gluons,
a gluon pair has $L_{ij}=\log(\mu^2/|s_{ij}|)+i\pi$ for the
same crossing and no imaginary part otherwise. Here
$|s_{ij}|=2p_i\cdot p_j$. A gluon and a massive final quark use
$\log(\mu m_j/|s_{ij}|)$. For two final quarks the kernel is
$-(\chi-i\pi)\coth\chi$ with $\cosh\chi=p_i\cdot p_j/(m_i m_j)$.

The finite column is in the native CutTools convention. The
OneLOop scalar library multiplies the dimensionally regulated
integrals by
$\Gamma(1-2\epsilon)/[\Gamma(1-\epsilon)^2\Gamma(1+\epsilon)]$.
Relative to a library dividing by $\Gamma(1+\epsilon)$ this adds
$\pi^2/6$ times the double pole. The conversion matters for genuine
massless external gluon singularities.

The massive [private UFO](../charged-decay-madloop/decays.py)
preserves every generated rational term. Its $GG$ quark-bubble
vertex has a mass term for the two heavy slots. Each of the other
four slots needs the corresponding massive term as in
[the explicit quark-bubble replay](../quark-pair-madloop/rational.py).
For an exchanged gluon of momentum $k$ this adds
$-2 a_s\sum_{\rm light\ slots}m_q^2/k^2$ times just the exchange
amplitude. We record this contribution separately from the unmodified
MadLoop result and the pole and field shifts. Neither the installed
UFO nor a HEPCAT amplitude is used to tune any term.

## Spin choices with zero Born amplitude

For ten out of the sixteen physical spin choices the incident
helicity sum differs from the outgoing helicity sum. The all-incoming
tree amplitude then vanishes. We run a separate MG5_aMC calculation
using `generate g g > g g QED=0 [sqrvirt=QCD]` and the same massive
quarks. [The driver](gg_square.py) calls [the squared-amplitude
probe](zero.f) for all ten states at each of the three points.
Multiply the fixed-helicity output by $8^2\times2$ to undo the
incident color average and the identical final pair divisor. The
[30 squares](zero-born.csv) are sums over all external colors with
no spin average or symmetry factor. They test magnitudes and
relative color interference, leaving an overall phase undetermined.

There is no local field or coupling normalization proportional to a
nonzero Born term here. The [diagnostic table](zero-controls.csv)
retains the unmodified rational-vertex and full massive-vertex
results separately with their single and double pole diagnostics.
To implement the massive correction before squaring, we use the
generated bottom and top rational coupling for each of the four
other quarks, replacing only the quark mass. All other generated
matrix elements and color factors are unchanged. The substitutions
are made only in the scratch copy. These independent amplitude
squares also test the massive prescription used in the virtual
interference comparison.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/gluon-elastic.XXXXXX")
cd "$work"
d="$root/tests/checks/gluon-elastic-madloop"
python3 -B "$d/four_gluons.py" "$MG5" "$UFO"
python3 -B "$d/gg_square.py" "$MG5" "$UFO"
~~~

Append `--reuse` to rebuild existing exports or `--replay` to read
the saved records. The local archive is
`tests/results/gluon-elastic-mg/gluon-elastic-madloop-raw.zip`.
A new calculation does not require any cache.

## Infrared-finite jet coefficient

For the four-gluon process follow the [host instructions](../../../Documentation/Source/SM-loop-hosts.md)
with the incoming list `G G G G`. The calculation requires at least two
anti-kt jets with radius 0.4 above the transverse momentum cut. The
five-gluon real emission uses a separate MadGraph standalone calculation
in the reference run. The two integrations use the same slicing prescription,
jet measurement, Born profile and factorization terms. Comparing them does
not measure the finite slicing error.

Run this additional check from the repository root to vary the soft and
collinear cutoffs independently and together. It uses the model-1 parameters
and 8,388,608 draws per choice of cutoffs at 500 GeV.

~~~sh
mkdir -p tests/results
c++ -O3 -std=c++17 -Icsource/sm_loop_hosts/particle \
  tests/checks/gluon-elastic-madloop/slicing.cpp -o tests/results/gg-slicing
tests/results/gg-slicing
~~~

The columns give both cutoffs, the seed, the unresolved and hard terms,
their sum and its sampling error in the normalization of the angle-averaged
Born square. The sum excludes the cut-independent Born and virtual terms.
In the reference run the central sum was −112.44 ± 0.47. The changes
ranged from −0.81 to +0.62 on halving or doubling one cutoff and on
halving the soft and quartering the collinear cutoff together. The
variation is a check of stability at this precision, not a bound on
the error from omitted powers of the cutoffs.

## Asymmetric dijet cuts and inclusive jet counting

Equal transverse momentum thresholds make the rate particularly sensitive
to recoil near the threshold. See [Banfi and Dasgupta](https://arxiv.org/abs/hep-ph/0312108)
for the logarithms associated with symmetric cuts. We use
[anti-kt](https://arxiv.org/abs/0802.1189) and four-momentum recombination.
For the Born process and both longitudinally boosted beam remnants the two
jets have identical transverse momenta. Lowering the second jet threshold
therefore changes only the resolved real integral. With three partons the
second jet has at least half the transverse momentum of the first by
momentum conservation.

Use `--second-jet-fraction r` to require the subleading jet to pass a
fraction $r$ of the leading cut. Set $1/2\le r\le1$. Alternatively,
`--count-jets` counts each jet above the leading cut, including three jets
if all three qualify. In that case the Born, virtual and integrated
subtraction terms all receive a factor of two. A jet count and an event
count are different observables.

Set the paths as in the [host guide](../../../Documentation/Source/SM-loop-hosts.md).
The leading cut is $\sqrt{s}\sqrt{1-c^2}/2$ for `--cut c`. Run from the
repository root with a fresh scratch directory.

~~~sh
d=$(mktemp -d "$PWD/tests/results/gg-measures.XXXXXX")
"$b/hepcat-loop" models G G G G --spinas "$d/gg"
python3 -B "$d/gg/run_hosts.py" --build "$b" --spinas "$SP" --calchep "$CH" \
  --madgraph "$MG" --native-ufo "$UFO" --output "$d/baseline" \
  --points 12 --iterations 3 --seed 8411 --jet-draws 1048576 \
  --reference-points 64 --reference-seed 27364
python3 -B "$d/gg/run_hosts.py" --build "$b" --spinas "$SP" --calchep "$CH" \
  --madgraph "$MG" --native-ufo "$UFO" --output "$d/asym" \
  --map-cut --cut .916515138991168 --jet-radius .6 --second-jet-fraction .6 \
  --points 48 --iterations 3 --seed 8411 --jet-draws 4194304 \
  --reference-points 64 --reference-seed 27364
~~~

The first command after export requires two jets above 150 GeV at
$R=0.4$. The second requires 100 and 60 GeV at $R=0.6$. The angle grid
for each leading threshold also suffices for other infrared-safe
selections with the same two-body acceptance. The following control
checks the three-parton selection against explicit sequential
recombination, then recomputes the resolved integrals for six
measurements and four slicing choices each.

~~~sh
t=tests/checks/gluon-elastic-madloop
c++ -O3 -std=c++17 -Icsource/sm_loop_hosts/particle "$t/measurements.cpp" \
  -o "$d/measurements"
"$d/measurements" 8388608 > "$d/scan.tsv"
python3 -B "$t/jet_scan.py" "$d/scan.tsv" "$d/baseline/native" "$d/asym/native"
~~~

The last column combines the virtual and resolved sampling uncertainties.
Selections at the same leading cut share the virtual angles. The same
resolved random shifts are reused across selections at a given slicing
choice, so differences between such rows are correlated. Neither the
sampling errors nor the slicing variation estimate missing higher orders.
The gluon coefficient excludes massive quark pairs and omits parton
densities. The numerical reference uses MadLoop and MadGraph matrix
elements with the same gluon measurement and integrated slicing terms.
It does not test native MadFKS subtraction for inclusive hadronic jets.

For $\sqrt{s}=500$ GeV and $(\delta_s,\delta_c)=(10^{-3},10^{-6})$,
the [HEPCAT scan](jet-scan.tsv) gave the following results. The virtual
terms use two random angles per stratum in 32 equal strata of
$z/(1-z)$, with $z=|\cos\theta|$ and seed 27364. For 150 GeV we reused
the checked angular grid of the [original survey](../../SM-1-loop-inventory/radiation-rates.tsv),
row 118, reproduced by the baseline command above. For 100 GeV we
generated a new grid with the wider angular range in the asymmetric run.
Each resolved integral uses 8,388,608 draws.

| Selection | R | Thresholds (GeV) | Born (pb) | Fixed-order sum (pb) |
|---|---:|---:|---:|---:|
| Dijet | 0.4 | 150, 150 | 1695.92 | −2432.1 ± 10.0 |
| Dijet | 0.6 | 150, 150 | 1695.92 | −2101.0 ± 9.8 |
| Dijet | 0.6 | 150, 100 | 1695.92 | −163.3 ± 12.0 |
| Jet count | 0.6 | 150 | 3391.84 | −2110.8 ± 21.8 |
| Dijet | 0.6 | 100, 100 | 4573.88 | −5333.2 ± 49.2 |
| Dijet | 0.6 | 100, 60 | 4573.88 | 1283.6 ± 58.9 |

With the leading threshold held at 100 GeV, allowing a second jet down to
60 GeV changes the sign. The extra events come entirely from the resolved
integral. Varying the slicing cutoffs independently and together gave
1265.2 to 1283.8 pb for this selection. The correction remains large
relative to the Born value. A positive sum alone cannot establish
perturbative convergence.

The [separate 100, 60 GeV host run](asymmetric.tsv) gave 1169.1 ± 174.4 pb in
CalcHEP and 1554.1 ± 223.3 pb in MadEvent. The independent matrix-element
integration gave 1198.5 ± 69.2 pb. The hosts share a resolved sampling
error of 57.8 pb included once in each quoted uncertainty. The 64 virtual
points agreed to $2.63\times10^{-14}$ relative to the Born square.
The maximum relative difference in the 1,799,636 resolved real matrix
elements was $4.92\times10^{-10}$. The [reference diagnostics](asymmetric-diagnostics.json)
record the real seed, accepted draws and the contributions before
the common conversion to pb. The `native_mg` column denotes the matched
MadGraph and MadLoop integral described above.
