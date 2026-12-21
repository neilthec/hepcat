# Neutral bosons to neutrino pairs at one loop

The [driver](neutrinos.py) evaluates $AA,AZ,Ah,hh,ZZ,Zh\to\nu_i\bar\nu_i$
for $i=e,\mu,\tau$. The first incident particle travels along $+z$.
The outgoing neutrino is in the $xz$ plane at positive $x$. We use
$(\sqrt{s},\cos\theta)=(300,0.3),(500,-0.4),(800,0.27)$ and
$\mu=M_Z$ in GeV. The input charge is the Thomson charge. All widths
vanish and all massive charged leptons and quarks retain their
[model 1](../../../models/vars1.mdl) masses and Yukawa couplings.
MG5_aMC 3.8.1 in Feynman gauge provides the amplitudes. No HEPCAT
amplitudes or fitted terms enter the checks.

| Initial state | Born | Loops | Rational terms | Native UV terms |
|---|---:|---:|---:|---:|
| AA | 0 | 74 | 0 | 0 |
| AZ | 0 | 86 | 2 | 4 |
| Ah | 0 | 74 | 10 | 2 |
| hh | 0 | 101 | 0 | 0 |
| ZZ | 2 | 136(+4) | 12 | 0 |
| Zh | 1 | 147(+2) | 25 | 0 |

## Reading the tables

The helicities are doubled and in physical order. Only
$(h_3,h_4)=(-1,+1)$ is physical. The averages sum the outgoing
spin and divide by the number of initial polarizations, with
no phase space or flux factor.

* The [117 induced spin rows](induced-helicity.csv) and
  [36 averages](induced-averaged.csv) contain $|V|^2$. The
  [complex coefficients](induced-coefficients.csv) use the
  MadLoop helicity phases. To match the independent
  [two-component projections](../neutrino-boson-reference/),
  change the overall amplitude sign for Ah. We retain the native
  spin labels, squared amplitudes and all sterile slots in
  [induced-flows.csv](induced-flows.csv).
* For the two remaining incident pairs the [108 spin rows](tree-helicity.csv)
  and [18 averages](tree-averaged.csv) give $|B|^2$ and both parts
  of $2B^*V$, first the single pole and then the finite term.
  We use the [complex interference probe](../quark-pair-madloop/capture.py)
  with the physical outgoing spin only and sum over every incoming
  polarization. The [subtractions](tree-subtractions.csv) list the
  bare interference, real shifts and any external phase separately.

## Independent calculation

The four induced channels are generated with `[noborn=QED]`.
For example, we export `a z > ve ve~` separately for each neutrino
flavor to retain the actual charged partner. We check the returned
square against the complex coefficient, and compare the sum of the
individual squares with the native spin average. Only AZ and Ah have
UV contributions. The same [precision replay](../neutral-boson-madloop/logkind.py)
as in neutral boson scattering retains the binary128 logarithm in
the generated photon to Z mixing term. The
[ordinary records](ordinary-flows.csv) preserve the original precision
conversion. All runs use quadruple integrand reduction and the
[on-shell scalar integral inputs](../charged-decay-madloop/decays.py).

For ZZ and Zh we use `[virt=QED]` and the private
[FullDecays model](../charged-decay-madloop/decays.py). The original
validation used the equivalent name Portal. We exchange whole lepton
generations, including the mass and Yukawa input of the charged partner.
The [probe](virtual.py) retains native rational terms. We supply the
massive on-shell shifts separately since the original UV vertices
assume massless light fermions. The two neutrino endpoint variations
give one left-handed field shift $\delta Z_\nu$. Write
$G=e/(s_Wc_W)$, $z=M_Z^2$, and $w_Z=\delta Z_{ZZ}/2$,
$w_h=\delta Z_{hh}/2$. At fixed external polarizations, the two
counterterm amplitudes divided by their respective tree amplitudes are

$$
\begin{aligned}
ZZ:\quad & 2(\delta G/G+w_Z)+\delta Z_\nu,\\
Zh:\quad & \delta G/G+w_Z+\delta Z_\nu
 +\delta z/z-\delta v/v+w_h+\delta z/(s-z).
\end{aligned}
$$

[The independent two-component currents](pair_terms.py) give the
tree interference weights for the two neutral exchanges and for
annihilation through the Z. The [Born and pole checks](tree-checks.csv)
are normalized to the corresponding averaged Born square. The largest
absolute differences from the independent signed reference in these units
are $3.38\times10^{-14}$ for the individual spins and
$1.20\times10^{-14}$ for the averages.

For the loop-induced channels the largest signed complex difference
is $6.82\times10^{-17}$. The largest square difference per largest
fixed-spin square at the point is $1.94\times10^{-14}$ and the
largest residual pole is $4.61\times10^{-19}$. With the original
precision conversion, the discrepancy in the signed amplitude reaches
$1.73\times10^{-11}$.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/neutrino-boson.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/neutrino-boson-madloop/neutrinos.py" "$MG5" "$UFO"
~~~

Append `--reuse` to recompile existing exports or `--replay` to read
the 60 raw records and twelve spin lists. The local archive is
`tests/results/neutrino-boson-mg/neutrino-boson-madloop-raw.zip`.
Regeneration requires no cache.
