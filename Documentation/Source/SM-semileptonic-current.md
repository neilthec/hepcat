# Semileptonic charged currents at one loop

Use the model names of the charged lepton and up-type quark to select
a process. For instance, `e,t` gives $\nu_e e^+\to t\bar b$ and
`E,T` gives $\bar\nu_e e^-\to\bar t b$. With diagonal mixing, the
three lepton doublets, three quark doublets and two charges give 18
reactions in each direction. To use quark beams, give the quark first.
For example, `t,e` gives $t\bar b\to\nu_e e^+$ and `T,E` gives
$\bar t b\to\bar\nu_e e^-$. Widths are zero, neutrinos are massless and every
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
correction, the two gluon ends lie on the same quark line. Contracting the two generators gives $C_F=4/3$. Include half
the QCD field shift of each quark. The split into EW and QCD pieces
allows the strong coupling to vary independently of the EW input.

For the inverse reaction interchange the initial and final pairs before
constructing the two-component spinors. The spatial momenta are then
$q$ for the beams and $p$ for the products. Both transfers are unchanged
at fixed $s,z$, while the gluon correction now acts on the incoming
quark pair. The real gluon emitter and spectator also move to legs 1
and 2. Use the initial quark masses in the recoil and flux.

## Symbolic and numerical output

`sew_semileptonic_current(sm,"e","t",{-1,1,-1,1})` returns `born`,
`ew`, `qcd` and `loop` for a single matching color. The last is
the sum of the two virtual terms. The corresponding numerical
`semileptonic_current(sm,"e","t",in)` uses the model strong
coupling by default. Its final optional argument is $\alpha_s$.
`evaluate(s,z)` reports one matching color for each helicity and
the color-summed Born square and complex interferences averaged over
the two charged beam spins. For `semileptonic_current(sm,"t","e",in)`
the average runs over four incident spins and nine incident colors.
The single color contraction has norm three in either direction. The virtual answer still requires real
photon and gluon emission before an inclusive rate can be formed.

Build with `HEPCAT_SM_PAIR=ON` and the matching SPINAS source tree.
The generated project accepts physical momenta in this order and
uses the scattering-plane convention for fixed helicities. It writes
288 sets of Born, EW and QCD formulas in both LaTeX and Mathematica.

```sh
"$build/hepcat-loop-formulas" models sm semileptonic.e.t.-+-+.ew latex
"$build/hepcat-loop-formulas" models sm semileptonic.E.T.+-+-.qcd mathematica
# Inverse quark channel, including NLO integration via run_hosts.py
"$build/hepcat-loop" models t B Ne e --require-crossing --spinas tests/results/tB-neE
dir=tests/results/semileptonic
"$build/hepcat-sm-loop" models semileptonic-current --spinas "$dir"
cmake -S "$dir" -B "$dir/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$dir/build"
"$dir/build/pair-run" models E T 500 0.4
"$dir/build/pair-run" models T E 500 0.4
ctest --test-dir "$build" -R sm_semileptonic_current --output-on-failure
```

## Independent checks

For future-directed external momenta define
$\cosh\chi_{ij}=p_i\cdot p_j/(m_i m_j)$,
$D_{ij}=\chi_{ij}\coth\chi_{ij}-1$ for initial to final and
$D_{34}=(\chi_{34}-i\pi)\coth\chi_{34}-1$ for the final pair.
The two infrared coefficients relative to Born for lepton beams are

$$
 \frac{\alpha}{2\pi}
 \left(\frac23 D_{23}+\frac13 D_{24}-\frac29 D_{34}\right),
 \qquad \frac{\alpha_s C_F}{2\pi}D_{34}.
$$

For quark beams replace $D_{23},D_{24},D_{34}$ by
$D_{14},D_{24},D_{12}$, respectively, with the same timelike
phase for the incident pair, $D_{12}=(\chi_{12}-i\pi)\coth\chi_{12}-1$.
The averaging factor is $3/36$ for a square or $6/36$ for a complex
interference in the single-color convention. See the
[inverse comparison](../../tests/SM-1-loop-inventory/scattering/inverse.md)
for the two independent NLO integrations and both HEPCAT hosts.

Check both, including their imaginary parts, cancellation of UV poles
and the finite change when the dimensional scale doubles. Compare
[signed amplitudes](../../tests/checks/semileptonic-current-reference)
and [MadLoop interferences](../../tests/checks/semileptonic-current-madloop)
at $(\sqrt{s},z)=(500,0.4),(800,-0.27)$ in GeV and at $\mu=M_Z,2M_Z$.
Every helicity uses its own nonzero Born normalization on this grid.
The top comparisons retain the reference external-field phase
conversion and the unmodified MadLoop values separately. Other
crossings and three-body decays require their own checks.
