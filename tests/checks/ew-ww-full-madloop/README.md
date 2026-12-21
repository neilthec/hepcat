# All electroweak virtual terms for W pair production

We compare $e^-e^+\to W^-W^+$ with the complete MadLoop virtual
interference, including its phase. The [driver](full.py) reads no
HEPCAT amplitudes, projections or fitted constants. The comparison
uses $2B^*V$, where $B$ is the coherent Born amplitude and $V$ is
the one-loop amplitude. If $B$ vanishes this test alone cannot
determine $V$. These are virtual matrix elements before combining
with real emission.

## What MadLoop supplies

MadGraph5_aMC 3.8.1 generates `e- e+ > w- w+ [virt=QED]` in Feynman
gauge with the `loop_qcd_qed_sm` UFO. The QCD order is zero.
We use no species, topology, helicity or loop filter. This includes
weak and photonic terms, closed fermions, unphysical scalars and
ghosts. The export reports four Born terms, 551 loop contributions
plus three equivalent ones and 102 local rational terms. We keep the
native $R_2$ vertices. We omit the stock UV vertices and external
field shifts in the private model copy. Their [massless light-fermion
assumptions](../ew-charged-pair-madloop/README.md) are inappropriate
for the massive external beam.

We use CutTools with quadruple-precision integrands and reduction.
The standard real interference is the primary output. A second
executable takes the imaginary part of the three Laurent coefficients
of $2B^*V$, including the final contraction with the local rational
vertices. We keep the momentum and coupling values fixed. The
[tree probe](../ew-ww-madloop/virtual.f) also records each Born term
interfered with $B$, plus the part of $Z$ exchange proportional to
`GC_68`. This provides the coefficients for the on-shell variations.

## What is supplied separately

[on_shell.py](on_shell.py) computes the shifts in the real on-shell
scheme. We take the charge in the Thomson limit. All widths are zero,
flavor mixing is diagonal, the Yukawa and pole masses agree and
$\mu=M_Z=M_W/\sqrt{1-s_W^2}$. The closed-fermion contributions use the
[independent fermion-loop subtractions](../ew-ww-madloop/ww.py).
The [bosonic functions](../ew-reference/reference.py) give the mass,
charge, mixing-angle and external W variations. The [massive lepton
self-energies](../ew-pair-weak-reference/shifts.py) give the weak parts
of $\delta m/m$, $\delta Z_L$ and $\delta Z_R$. For the photon
contribution we use $a=e^2/(16\pi^2)$ and $L=\log(\mu^2/m^2)$,

$$
\frac{\delta m_\gamma}{m}=-a(3\Delta_{\rm UV}+4+3L),
\qquad
\delta Z_{L,\gamma}=\delta Z_{R,\gamma}
=-a(\Delta_{\rm UV}+2\Delta_{\rm IR}+4+3L).
$$

To see how the shifts enter, write $B=B_\gamma+B_Z+B_h+B_\nu$.
Let $T$ be the $Z$ term with `GC_77` zero. The left parts of photon
and $Z$ exchange are
$B_{\gamma L}=2(s_W^2/c_W^2)(1-M_Z^2/s)T$ and
$B_{ZL}=(1-s_W^2/c_W^2)T$.
Both statements follow from the native Born couplings and the
transversality of the two on-shell W bosons at the neutral vertex.
At fixed external momenta and spin states the counterterm amplitude is

$$
\begin{aligned}
\delta B={}&(2\delta e/e+\delta Z_W) B
 +\delta Z_R(B_\gamma+B_Z)
 +(\delta Z_L-\delta Z_R)(B_{\gamma L}+B_{ZL})\\
&+\frac{\delta M_Z^2}{s-M_Z^2}B_Z
 +2\left(\frac{\delta c_W}{c_W}-\frac{\delta s_W}{s_W}\right)T
 +\left(\delta Z_L-2\frac{\delta s_W}{s_W}\right)B_\nu\\
&+\left(\frac{\delta m}{m}+\frac{\delta Z_L+\delta Z_R}{2}
 -2\frac{\delta s_W}{s_W}+\frac{\delta M_h^2}{s-M_h^2}\right)B_h .
\end{aligned}
$$

The counterterms enter as $2B^*\delta B$. Their interference is
real in this plane and convention. No residual from the comparison
is fed back into these coefficients.

## Tables and controls

We evaluate 36 twice-helicities in the order $e^-,e^+,W^-,W^+$ at
$\sqrt s=400,500,750$ GeV and $\cos\theta=-0.64,0.30,0.79$. The
angle is between the electron and the $W^-$. Beam `e` uses the
model 1 electron mass of 0.0005 GeV. Beam `x` sets its mass and
Yukawa mass to 35 GeV throughout the model. The [648 fixed-spin
rows](helicity.csv) and [18 spin averages](averaged.csv) use
independent MadLoop calls. Each average is also checked against the
sum over spins divided by four.

* `born` is $|B|^2$. `double_pole`, `bare_pole` and `bare_finite` are
  the direct real MadLoop coefficients before external shifts.
* `ct_uv`, `ct_ir` and `ct_finite` are the separate shifts above.
  `single_pole` and `finite` include them.
* `imag_double_pole`, `imag_single_pole` and `imaginary` give the
  corresponding imaginary coefficients directly from the second
  executable. The two double poles vanish.
* `soft_pole` and `imag_soft_pole` are predictions from the
  [massive soft factor](../ew-ww-box-reference/README.md) multiplying
  $2|B|^2$. The largest complex pole difference was below
  $4.03\times10^{-15}$ in units of the spin-averaged Born square.

We keep the [native fixed-spin](native-helicity.csv) and
[native averaged](native-averaged.csv) tables. After initialization
the OneLOop on-shell threshold is $10^{-9}$ GeV$^2$ for all runs.
In the main tables we additionally restore external squared masses
at the scalar integral interface within $10^{-9}$ GeV$^2$ of their
known values. The same prescription is used for the [box
checks](../ew-ww-box-madloop/README.md). The other invariants are
well separated from the external mass shells on this grid. The main
and native tables use identical spin states, numerators, couplings
and shifts. For beam `e` the largest change in the finite real part
was $3.68\times10^{-4}$ in units of the spin-averaged Born square.
For the imaginary part it was $7.11\times10^{-5}$. For beam `x` the
shifts in either part were below $1.61\times10^{-13}$. The pole
coefficients agreed exactly for both beams.

At 750 GeV and $-0.64$ we repeat each unpolarized component for
both beams with reversed reduction order, double the scale and a
tenfold wider restoration window, one change at a time. The bare
finite part shifts by $\log(4)$ times the bare single pole under
the scale change. The largest discrepancy in these checks was below
$2.42\times10^{-15}$ in units of the spin-averaged Born square.

## Reproduction

Use the [MG5_aMC installation and UFO](../sm-loop-madloop/README.md).
From the repository root, with absolute paths without spaces, run

```sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/ew-ww-full-madloop"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/ww-full.XXXXXX")
cd "$work"
python3 "$ref/full.py" "$MG5" "$UFO"
```

The private copy and generated project stay in that directory.
Use `--reuse` to rebuild the probes there and `--replay` to check
and regenerate the four tables from the saved raw outputs.
