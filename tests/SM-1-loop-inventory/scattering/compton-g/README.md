# Direct two-quark channels with external gluons

The [physical list](order.py) includes the following direct MadLoop
projects. Each project represents three generations with all six quark
masses and Yukawa couplings present.

| Slots | Physical reactions | Count |
| --- | --- | ---: |
| 0 to 23 | $Gq\to Vq$ or $Vq\to Gq$ with $V=\gamma,Z,h$ | 72 |
| 24 to 27 | $Gq\to Gq$ | 12 |
| 28 to 35 | $Gq\to Wq'$ or $Wq\to Gq'$ | 24 |
| 36 to 43 | $q\bar q\to G V$ with $V=\gamma,Z,h,G$ | 24 |
| 44 and 45 | $q\bar q'\to W G$ | 6 |

For the transfer reactions both fermion charges are included. The
`process` column gives the two bosons in beam and daughter order,
or in outgoing order for annihilation. The `field` column gives
the incident quark or antiquark. Helicity labels are doubled and
follow the physical order of the four external legs. Fixed rows
include the initial color average only. Empty spins denote a sum
over final spins and an average over initial spins. No symmetry
divisor enters the point comparison, even for two final gluons.

Use the [independent reference setup](../inverse.md#independent-phase-space-points).
For example, to test elastic scattering, run in a fresh directory.

~~~sh
d="$PWD/tests/SM-1-loop-inventory/scattering/compton-g"
out="$PWD/tests/results/compton-g"
mkdir -p "$out"
(cd "$out" && python3 -B "$d/madloop.py" "$MG5" "$UFO" --index 24)
python3 -B "$d/test_gluons.py"
~~~

Omit `--index 24` to run all projects. Each `comptonN.csv`
has the [Compton columns](../compton/) followed by the real and
imaginary parts of the QCD double pole. The [independent local
terms](terms.py) use the physical beam masses and the two ordered
generator products in the [fusion reference](../../../checks/gluon-quark-madloop/).
The two-gluon exchange momentum is spacelike for $Gq\to Gq$
and timelike for $q\bar q\to GG$. The massive rational term
must use its actual invariant. The soft logarithms acquire an
imaginary part when both colored legs are incident or both outgoing.

Each `gluonN-ct.csv` retains the uncorrected poles and finite
interference in the same normalization, the local shifts, the
missing light-slot mass term in the gluon bubble and the Ward
control. The finite interference in `comptonN.csv` uses the native
CutTools convention. The two columns `pi2_double_re` and
`pi2_double_im` give $\pi^2/6$ times the double pole separately.
Subtract this conversion for a convention dividing by
$\Gamma(1+\epsilon)$. In the scale check with
$L=\log(\mu^2/M_Z^2)$, each power of $g_s$ in the tree adds
$7g_s^2 L |B|^2/(16\pi^2)$ to the QCD finite interference
in addition to the single-pole term and half the double pole
times $L^2$. The point checks alone do not determine a jet rate.
