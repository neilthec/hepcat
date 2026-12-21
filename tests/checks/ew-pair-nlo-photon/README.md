# Photonic part of charged-pair production at NLO

These are independent integrated references for the photonic correction
to $e^-e^+\to t\bar t,b\bar b,\mu^-\mu^+$, including boxes between the
open lines. The tree amplitude contains photon, $Z$, neutral Goldstone
and Higgs exchange. We sum over spins and colors and divide by four for
the incident spins. Vacuum polarization and the weak correction belong
to [the separate weak calculation](../ew-pair-nlo-madloop/README.md).
To combine them, add the weak **correction** to the photonic
**inclusive** rate, counting the tree only once.

## Definition of the rates

`rates.csv` lists the incident energy, minimum final pair mass and
renormalization scale in GeV. The cross sections are in pb with
$1\ {\rm GeV}^{-2}=389379338$ pb. The three energies are 400, 500
and 750 GeV. Integrate over the full angular range. For the top pair
the minimum is $2m_t$. Require a minimum pair mass of 200 GeV for
bottom and muon production. The latter cut excludes radiative return
to a zero-width $Z$ or Higgs pole. We keep the masses in model 1, use
$\mu=M_Z$ and take zero widths throughout. There are no top decays or
QCD corrections.

* `born` gives the tree rate, `virtual` the finite part of the
  integrated $2\operatorname{Re}(B^*V_\gamma)$ from MadLoop.
* `double_pole` and `virtual_pole` are its $1/\epsilon^2$ and
  $1/\epsilon$ coefficients. The latter cancels `real_pole`.
  We remove the common $(4\pi)^\epsilon/\Gamma(1-\epsilon)$.
* `real` is `soft` plus `remainder`. The last column `inclusive`
  is `born + virtual + real`. The cuts and pole convention must be
  the same if comparing the finite parts separately.

## Independent matrix elements

We reuse the [massive-beam MadLoop driver](../ew-photonic-madloop/README.md).
Each private copy of MG5_aMC 3.8.1's `loop_sm` has two charged species.
The second species uses the generated variable names of the top.
For each final state we set its electric charge, $Z$ couplings and
chiral structures, Yukawa mass, pole mass and Goldstone sign using
the corresponding flavor in `loop_sm`. The photonic external wave,
Yukawa and rational terms use that charge. We sum the spectator colors
with multiplicity three for quarks and one for muons. We check the
Born weights against the [other UFO](../ew-pair-weak-madloop/combined.csv)
at three energies for every channel.

MadLoop supplies 22 virtual contributions, eight rational and 40 UV
terms. We run CutTools with a quadruple-precision integrand, the
mass-shell and real logarithm precision settings described in the
driver and no helicity filter. Every sample must return status 120.
We integrate the polar cosine on each half interval. With incident and
final speeds $a,b$ and $\delta=1/(ab)-1$, use
$|u|=1-\delta[(1+1/\delta)^t-1]$ for $0<t<1$ to resolve the
forward logarithms. The two-body flux and phase-space factor per
unit cosine is $b/(32\pi sa)$.

For real emission MadGraph generates all 16 contributions. We promote
the entire tree, including the model and HELAS functions, to binary128
with GNU Fortran. The test compares this amplitude with 180
[earlier binary64 values](../ew-charged-pair-madloop/physical_real.csv).
At $r=10^{-4}$, $|z|=0.9999$ the binary64 subtraction of neighboring
invariants can lose seven digits. The largest raw relative change is
$1.24\times10^{-7}$ or less, and the largest after weighting by
$r(1-|z|)$ is $1.24\times10^{-15}$. Away from those regions, with
$r>0.01$ and $|z|<0.99$, it is below $1.1\times10^{-14}$.

## Soft integral and finite remainder

We integrate independently of HEPCAT. Assign signed charges
$Q_i=(+1,-1,Q_f,-Q_f)$ and center-of-mass velocities
$\mathbf v_i$ to the four particles at the two-body point. For a photon
direction $\mathbf n$ combine each ordered pair of soft denominators
with a Feynman parameter $y$. Write
$\mathbf v=y\mathbf v_i+(1-y)\mathbf v_j$, $v=|\mathbf v|$ and
$D=1-v^2$. With the polar axis along $\mathbf v$ the photon average is

$$
\frac12\int_{-1}^{1}\frac{(1-c^2)^{-\epsilon}}{(1-vc)^2}\,dc
=\frac1D\left[1+\epsilon\left(\frac{2\operatorname{atanh}v}{v}-\log4\right)\right]
+O(\epsilon^2).
$$

This follows on substituting $(c-v)/(1-vc)$ for the angular variable.
Use the continuous limit at zero speed. Define the differential weight

$$
dH_{ij}=-\frac{\alpha}{\pi}Q_iQ_j
\frac{1-\mathbf v_i\cdot\mathbf v_j}{D}\,dy\,d\sigma_B .
$$

The numerical integral in $y$ uses $\log[y/(1-y)]$ from $-78$ to
$78$ in steps of three with Gauss quadrature on each interval.
Diagonal terms are independent of $y$. Let $H=\sum_{ij}\int dH_{ij}$,
$x=2E_\gamma/\sqrt{s}$, $x_m=1-M_{\min}^2/s$ and
$K=x_m\sqrt{s}/2$. Integration of $E_\gamma^{-1-2\epsilon}$ gives
the real single pole $-H/2$ and the finite soft term

$$
 \sum_{ij}\int dH_{ij}\left(\log\frac{2K}{\mu}
             -\frac{\operatorname{atanh}v}{v}\right).
$$

We add the convergent integral
$\int_0^{x_m}(x\,d\sigma_{\rm real}/dx-H)\,dx/x$, substituting
$x=x_m(1-t^2)$. For the two outgoing fermions the recoil speed is
$b'=\sqrt{1-4m_f^2/[s(1-x)]}$. The angular average of the MadGraph
square enters as

$$
 x\,\frac{d\sigma_{\rm real}}{dx}=
 \frac{x^2 b'}{256\pi^3 a}\,
 \left\langle|\mathcal M_{\gamma}|^2\right\rangle .
$$

The [radiation coordinates](../ew-charged-pair-madloop/README.md)
use $r=x/(1-4m_f^2/s)$, the beam cosine $z$, the final fermion cosine
$c$ in the recoiling pair frame and the relative azimuth. Multiply the
complete spin sum by $(1-a^2z^2)^2(1-b'^2c^2)^2$ to remove the angular
denominators. After averaging the azimuth and both signs of each cosine
the numerator is at most cubic in each squared cosine. For example,
an initial-emission square has at most four beam powers and two final
powers before the unused final denominator contributes four additional
powers. Interpolate using four nodes in each squared cosine. Integrate
the basis with moments
$\int_0^1 u^{2j}/(1-\beta^2u^2)^2\,du=
{}_2F_1(2,j+1/2;j+3/2;\beta^2)/(2j+1)$.
This treats the narrow cones without a finite angular cutoff.

## Reproduction

Use Python 3 with NumPy and mpmath, GNU Fortran supporting
`-freal-8-real-16`, C++, Make and a clean MG5_aMC 3.8.1 installation.
Start in the HEPCAT repository. Use absolute paths without spaces.

```sh
root="$PWD"
src="$root/tests/checks/ew-pair-nlo-photon"
mkdir -p tests/results
work=$(mktemp -d "$root/tests/results/ew-nlo-photon.XXXXXX")
cd "$work"
python3 -B "$src/prepare.py" /path/to/MG5_aMC_v3_8_1
python3 -B "$src/rate.py"
```

The two quadrature orders are 24 and 40 for both the virtual scattering
angle on each half interval and the real-energy integral. The second run
also reverses the CutTools reduction order, increases the soft parameter
order from 16 to 22, varies the interpolation nodes near the endpoints
and increases the azimuthal order from three to four. Compare at equal
orders. This is a validation of matched MadLoop and MadGraph matrix
elements with independent quadrature and subtraction. It does not use
the automatic MadFKS integrator.

## Repeat the comparison with a different minimum pair mass

A cut on the invariant mass of the outgoing pair affects only the real
photon integral when the beam energy is fixed and all angles are accepted.
The two-body Born and virtual events retain the full collision energy.
For a new cut $M$, use $x_m=1-M^2/s$ and integrate the finite remainder
again with freshly generated MadGraph radiation. The change of the
integrated soft term is $H\log(x_m/x_{m,\mathrm{old}})$, where $H$ equals
minus twice the stored real single pole.

The following command uses the same MG5_aMC 3.8.1 installation and
dependencies as above. Run it from the HEPCAT root with an empty work
directory. Without the last option it checks the original 200 GeV cut.

```sh
src="$PWD/tests/checks/ew-pair-nlo-photon"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/ew-replay.XXXXXX")
cd "$work"
python3 -B "$src/replay.py" /path/to/MG5_aMC_v3_8_1 --min-pair-mass 400
```

The default channel is $e^-e^+\to\mu^-\mu^+(\gamma)$ at 500 GeV.
Use `--field b` for the electroweak correction to bottom production
or `--energy` to select 400, 500 or 750 GeV. Keep the cut above the
zero-width neutral poles and below the collision energy. The script
checks the model inputs, Born agreement and pole cancellation before
combining rates. It takes the photonic virtual term from `rates.csv`
and the weak correction, including the independently calculated on-shell
counterterms, from [the weak reference](../ew-pair-nlo-madloop/README.md).
It counts the Born contribution once. The subtraction and quadrature
are independent of HEPCAT. The result uses MadGraph and MadLoop matrix
elements with a separate integration procedure. MadFKS does not run here.

At 500 GeV with $M=400$ GeV, the two quadrature choices in
[replay-400.csv](replay-400.csv) give 0.501771394549 and
0.501771394639 pb. The difference of $9.0\times10^{-11}$ pb measures
the change with integration order. The default replay recovers
0.596868361646 pb at the higher order.
