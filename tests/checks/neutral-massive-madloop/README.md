# Z decay to three neutrino flavors with physical charged partners

The [driver](neutral.py) asks MadLoop for each of
$Z\to\nu_e\bar\nu_e$, $Z\to\nu_\mu\bar\nu_\mu$ and
$Z\to\nu_\tau\bar\nu_\tau$ separately. The neutrinos in model 1
are massless. Their charged partners in the loops have masses
$0.0005$, $0.105$ and $1.777$ GeV, respectively. Each export
retains one Born term, seven loops and two local $R_2$ terms.
This differs from the [massless charged-partner
check](../neutral-madloop/README.md), where MadGraph groups the
three neutrinos into a single channel.

## Inputs and separation of the calculation

We use the [electroweak UFO](../sm-loop-madloop/README.md) in
Feynman gauge. The widths vanish, the flavor mixing matrix is the
identity and the Yukawa masses equal the pole masses. The charge
$e=0.31333$ is defined in the Thomson limit. We set $s_W=0.474$,
$M_W=80.385$ GeV, $M_Z=M_W/\sqrt{1-s_W^2}$ and $M_h=125$ GeV.
All six quark masses come from `models/vars1.mdl`. They enter
through the on-shell parameter and Z residue corrections.
No quark loop attaches directly to the external neutrinos.

MadLoop supplies the full unrenormalized vertex with the native
rational terms. We omit the [stock UV terms for massless light
fermions](../ew-charged-pair-madloop/README.md) in a private
copy of the UFO. The [independent shifts](shifts_neutrino.py)
use real on-shell masses and residues. With $B$ the tree amplitude,

$$
 \frac{\delta B}{B}=\frac{\delta e}{e}
 -\frac{\delta s_W}{s_W}-\frac{\delta c_W}{c_W}
 +\frac12\delta Z_{ZZ}+\delta Z_{\nu L}.
$$

The two neutrino ends supply one full left-handed field variation.
For internal squared masses $(a,b)$ and the corresponding squared
coupling $g^2$, take
$(m_\ell^2,M_W^2,e^2/(2s_W^2))$ and
$(0,M_Z^2,e^2/(4s_W^2 c_W^2))$. At zero external squared mass,

$$
\delta Z_{\nu L}
=\sum\frac{g^2}{16\pi^2}\left[
 1-\left(2+\frac{a}{b}\right)
 \int_0^1 dx\,x\left(\Delta_{\rm UV}+
 \log\frac{\mu^2}{(1-x)a+xb}\right)\right].
$$

The constant 1 follows from the pole multiplying the
$2\epsilon$ part of $2-D$. The charged scalar supplies $a/b$.
The [bosonic functions](../ew-reference/reference.py) and
[closed fermion moments](../ew-fermion-pair-madloop/subtraction.py)
give the other shifts, including
$\delta Z_{ZZ}=-\operatorname{Re}\Sigma'_Z(M_Z^2)$.
No absorptive external residue is included. The reference uses
no HEPCAT amplitude or numerical target.

## Reading and reproducing the data

The [12 averages](averaged.csv) and [144 spin rows](helicity.csv)
use $\mu=M_Z,2M_Z$ and neutrino polar cosines $0.60,-0.27$ in
the Z rest frame. `mass` is the charged partner mass in GeV.
`h1,h2,h3` are twice the Z spin projection along the reference axis,
neutrino helicity and antineutrino helicity. The separate unpolarized
call sums the outgoing spins and divides by three.

* `born` is $|B|^2$. `double_pole`, `bare_pole` and `bare_finite`
  are the real interference $2\operatorname{Re}(B^*V)$ before
  external subtractions. `ct_uv` and `ct_finite` give the additional
  terms and `single_pole` and `finite` give the corresponding sums.
* `imag_single_pole` and `imaginary` give
  $2\operatorname{Im}(B^*V)$ from a [second projection of both
  the loop reduction and the rational sum](../gluon-quark-vacuum-madloop/vacuum.py).
  This checks the imaginary part only where $B$ is nonzero.
* The squared matrix elements are in GeV$^2$. There is no phase
  space, flux or decay-width normalization.

The checks cover the analytic Born spin weights, zero forbidden
helicities, rotation of the decay axis, spin sums, cancellation of
poles, doubling the scale and reversing the reduction order.
We use quadruple-precision CutTools integrands, require status 120
and set the OneLOop mass-shell threshold to $10^{-9}$ GeV$^2$
after initialization. The largest control discrepancy divided by
the averaged Born square was below $8.72\times10^{-16}$.

From the repository root, supply absolute paths without spaces.

```sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/neutral-massive-madloop"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/neutral-massive.XXXXXX")
cd "$work"
python3 "$ref/neutral.py" "$MG5" "$UFO"
```

Use `--reuse` to rebuild the probes in the generated projects and
`--replay` to repeat the checks from the 48 saved raw outputs.

## Integrating the decay with the local vertex in MadLoop

[widths.py](widths.py) puts the on-shell variation above in a private
UFO **before** generating the three processes. It evaluates that variation
at the model 1 masses and $\mu=M_Z$ using the
[independent on-shell calculation](shifts_neutrino.py). The coefficient
multiplies the original left-handed $Z\nu\bar\nu$ coupling. These
mass-dependent UV coefficients replace the light-mass approximation in
the distributed electroweak UFO. They come from the independent validation
calculation. The private UFO is valid only for these inputs and this decay.

[MadLoop](https://arxiv.org/abs/1103.0621) computes the Born square and
the full signed interference with the
[electroweak model](https://arxiv.org/abs/1804.10017) in Feynman gauge.
The generator reports one Born contribution, seven loop contributions,
two rational terms and two UV entries for each flavor. MadLoop combines
the pole and finite parts of the local interaction with the ordinary loop
and rational terms. No HEPCAT matrix element or HEPCAT numerical target
enters that calculation. This check shares the on-shell shift calculation
with the preceding test. It checks the placement and normalization of
those shifts in the generator.

The integration is separate from MadLoop. In the rest frame, let $B$ and
$V$ denote the spin-averaged Born square and the finite interference.
The final particles are distinct and massless. There is no real photon
contribution at this order. After the azimuthal integration,
$$
  \Gamma = \frac{1}{32\pi M_Z}\int_{-1}^{1}d\cos\theta\,(B+V).
$$
We evaluate both Gauss nodes $\cos\theta=\pm 1/\sqrt{3}$, repeat
with reversed CutTools order and check that the spin average is
independent of the angle. The driver checks the two poles and the sum
over the twelve spin assignments. The integration is deterministic and
uses no MadFKS or event generator.

In a new empty directory with the same MG5 and UFO paths, run

```sh
python3 -B "$ref/widths.py" "$MG5" "$UFO"
```

The [partial widths](widths.csv) are in GeV. For each flavor,
the result agrees with the separately subtracted MadLoop result and
the [signed Feynman calculation](../neutral-massive-reference/).
For the latter, if $g_L$ is the tree coupling and $r$ is the
one-loop amplitude divided by the tree amplitude, then
$\Gamma_B=M_Z g_L^2/(24\pi)$ and
$\Gamma_{\rm int}=2\Gamma_B\operatorname{Re}r$.
The largest difference among the Born, interference and total widths
divided by the Born width was below $4.9\times10^{-16}$.

The MG5_aMC 3.8.1 UFO exporter wrote numerical literals with seven
significant figures even in the higher-precision Fortran code. The driver
expresses each coefficient as a sum of short decimal terms before export
so that the pole and finite terms retain their precision. The largest
remaining pole in the spin average divided by the Born square was below
$2.9\times10^{-18}$.
