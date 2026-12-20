# Integrated neutrino beam reference

`rates.csv` uses a physical electron-neutrino and electron-antineutrino
beam at $\sqrt{s}=200$ GeV, $\mu=91.188$ GeV, with the same inputs and
final particle labels as the [four-fermion checks](README.md). Each of
the five channels has only a neutral current at Born level. There are
no experimental cuts. The photon is fully inclusive, the quark rates
are partonic and QCD corrections are excluded.

## Angular integration

The Born square and the three coefficients of the renormalized virtual
interference are independent **MadLoop** results. The script samples
the actual matrix element at every node rather than interpolating any
of the pointwise CSVs. For each coefficient $X$ it evaluates

$$
 \frac{4}{32\pi s} \int_0^\pi \sin\theta\,\mathrm d\theta\ X(\cos\theta).
$$

The factor of four removes MadLoop's average over both helicities on
each incident neutrino. Each physical beam has just one spin state.
The output columns from `born` onward have units of GeV$^{-2}$.
The finite virtual column `finite` excludes the Born contribution.

Gauss-Legendre orders 24 and 48 apply to the polar angle. Between
these two runs, the largest relative differences over all five
channels were $6.3\times 10^{-15}$ or less for the Born contribution,
$1.5\times 10^{-9}$ or less for the finite virtual term and
$6.3\times 10^{-11}$ or less for the inclusive result. These are
convergence checks rather than statistical integration errors.

## Independent real correction

Only the outgoing massless fermion pair radiates in these channels.
With an unrestricted angular integral, either chiral final current
gives the same inclusive correction relative to its Born term.
We use the integrated antenna from A. Gehrmann-De Ridder, T. Gehrmann
and E. W. N. Glover, [Eqs. (2.11) and (5.6)](https://arxiv.org/abs/hep-ph/0505111).
Replace the color coupling by the electromagnetic charge factor.
The common factor $(4\pi)^\epsilon/\Gamma(1-\epsilon)$ is stripped
in the MadLoop convention. To match it, multiply the integrated
antenna by $e^{-\epsilon\gamma_E}\Gamma(1-\epsilon)$, whose quadratic
term contributes $\pi^2/12$ times the double pole.

The three resulting real coefficients in units of
$\sigma_{\rm Born}\alpha Q_f^2/(2\pi)$ are

$$
 2,\qquad 3+2L,\qquad \frac{19}{2}-\pi^2+3L+L^2,
 \qquad L=\log(\mu^2/s).
$$

The script checks cancellation of both virtual poles before adding
`real_finite` to `finite` and `born` for `inclusive`. Thus the final
column combines the independently integrated MadLoop terms with the
published photon integral. It is not a native MG5_aMC event sample.
This multiplicative photon correction does not apply to charged beams,
a $t$-channel charged current, or a cut on the photon.

## Run

Use the [same prerequisites and scratch directory procedure](README.md)
and install NumPy in the Python environment. Start with an empty
working directory, or supply `--reuse` if the `four` and `extra`
projects from the four-fermion check already exist.

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results
cd "$(mktemp -d tests/results/ew-rates.XXXXXX)"
python3 "$root/tests/checks/ew-four-madloop/rates.py" "$MG5" "$UFO"
```
