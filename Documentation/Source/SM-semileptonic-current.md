# Semileptonic charged currents at one loop

Use the model names of the charged lepton and up-type quark to select
a process. For instance, `e,t` gives $\nu_e e^+\to t\bar b$ and
`E,T` gives $\bar\nu_e e^-\to\bar t b$. With diagonal mixing, the
three lepton doublets, three quark doublets and two charges give 18
ordered reactions. Widths are zero, neutrinos are massless and every
charged mass is retained.

## Unequal masses on both currents

Order the physical particles as the incoming neutrino and antilepton
followed by the outgoing up-type quark and down-type antiquark. Set
$z$ equal to the cosine of the angle between legs 1 and 3. For lepton
mass $m$ and quark masses $m_u,m_d$ the incoming and outgoing spatial
momentum magnitudes are

$$
 p=\frac{s-m^2}{2\sqrt{s}},\qquad
 q=\frac{\sqrt{[s-(m_u+m_d)^2][s-(m_u-m_d)^2]}}{2\sqrt{s}} .
$$

Construct the two spinors on each outgoing leg separately, with
components $\sqrt{E+q}$ and $m_{\rm leg}/\sqrt{E+q}$. The method for
[leptonic currents](SM-leptonic-current.md) then applies directly to
the two rows and columns. Each divergence uses both adjacent masses.
For the product with the internal fermion on the upper current
removed, the lower three-link product has exterior squared masses
$s,m_u^2,m_d^2$, with the last two interchanged for the other order.
Dropping either mass would alter the infrared pole. Near a forward
direction use

$$
 t=\frac{m_u^2}{E_u+q}
       \left(\frac{m^2}{\sqrt{s}}-\frac{m_d^2}{E_d+q}\right)
       -2pq(1-z).
$$

The opposite transfer follows by interchanging $u,d$ and reversing $z$.
At real diagonal couplings the opposite charge follows by reversing
all four helicities and rotating the incoming neutral particle back to
the positive third axis. For twice-helicities $h$ this gives the phase
$h_1h_2h_3h_4$. The loop integrals retain their absorptive parts.

The electroweak correction includes virtual photons, weak products,
the charged two-point insertion and on-shell shifts. For the QCD
correction, the two gluon ends can only lie on the outgoing color
line. Contracting the two generators gives $C_F=4/3$. Include half
the QCD field shift of each quark. The split into EW and QCD pieces
allows the strong coupling to vary independently of the EW input.

## Symbolic and numerical output

`sew_semileptonic_current(sm,"e","t",{-1,1,-1,1})` returns `born`,
`ew`, `qcd` and `loop` for a single matching color. The last is
the sum of the two virtual terms. The corresponding numerical
`semileptonic_current(sm,"e","t",in)` uses the model strong
coupling by default. Its final optional argument is $\alpha_s$.
`evaluate(s,z)` reports one matching color for each helicity and
the color-summed Born square and complex interferences averaged over
the two charged beam spins. The virtual answer still requires real
photon and gluon emission before an inclusive rate can be formed.

Build with `HEPCAT_SM_PAIR=ON` and the matching SPINAS source tree.
The generated project accepts physical momenta in this order and
uses the scattering-plane convention for fixed helicities. It writes
144 sets of Born, EW and QCD formulas in both LaTeX and Mathematica.

```sh
"$build/hepcat-loop-formulas" models sm semileptonic.e.t.-+-+.ew latex
"$build/hepcat-loop-formulas" models sm semileptonic.E.T.+-+-.qcd mathematica
dir=tests/results/semileptonic
"$build/hepcat-sm-loop" models semileptonic-current --spinas "$dir"
cmake -S "$dir" -B "$dir/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$dir/build"
"$dir/build/pair-run" models E T 500 0.4
ctest --test-dir "$build" -R sm_semileptonic_current --output-on-failure
```

## Independent checks

For future-directed external momenta define
$\cosh\chi_{ij}=p_i\cdot p_j/(m_i m_j)$,
$D_{ij}=\chi_{ij}\coth\chi_{ij}-1$ for initial to final and
$D_{34}=(\chi_{34}-i\pi)\coth\chi_{34}-1$ for the final pair.
The two infrared coefficients relative to Born are

$$
 \frac{\alpha}{2\pi}
 \left(\frac23 D_{23}+\frac13 D_{24}-\frac29 D_{34}\right),
 \qquad \frac{\alpha_s C_F}{2\pi}D_{34}.
$$

Check both, including their imaginary parts, cancellation of UV poles
and the finite change when the dimensional scale doubles. Compare
[signed amplitudes](../../tests/checks/semileptonic-current-reference)
and [MadLoop interferences](../../tests/checks/semileptonic-current-madloop)
at $(\sqrt{s},z)=(500,0.4),(800,-0.27)$ in GeV and at $\mu=M_Z,2M_Z$.
Every helicity uses its own nonzero Born normalization on this grid.
The top comparisons retain the reference external-field phase
conversion and the unmodified MadLoop values separately. Other
crossings and three-body decays require their own checks.
