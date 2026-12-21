# Incoming gluons and a massive quark pair in MadLoop

[The driver](quarks.py) covers the six neutral final pairs for
$GA,GZ,Gh,GG$ and all three generations for each of $W^+G,W^-G$.
The order of incident particles fixes the beam along positive z.
The scattering angle is that of the quark except that for $W^-$ the
anti-up-type quark comes first. Use
$(\sqrt{s},\cos\theta)=(300,0.3),(500,-0.4),(800,0.27)$ in GeV,
replacing 300 by 400 for a top pair. We use $\mu=M_Z$, zero widths,
diagonal mixing, Thomson charge and [model 1](../../../models/vars1.mdl)
masses throughout.

MG5_aMC 3.8.1 generates each weak representation independently.
We permute complete generations, including all Yukawas. The
[probe](../neutrino-boson-madloop/virtual.py) uses quadruple
CutTools integrands and the matched scalar-integral shells. The
electroweak and strong corrections are read separately.
Each of the [EW](ew-helicity.csv) and [QCD](qcd-helicity.csv) tables
has 1,584 rows and 90 averages. Each row gives
the color sum of $|B|^2$ and both components of $2 B^*V$ for
the double pole, single pole and finite term at the twice-helicities
indicated. [EW](ew-averaged.csv) and [QCD](qcd-averaged.csv)
averages sum final spins and divide by all incident spin and color
multiplicities. The interference alone does not constrain amplitudes
orthogonal to the Born vector. The separate [signed calculation](../gluon-quark-reference/)
also probes those components.

## Color and external states

[The independent local calculation](operators.py) keeps two-component
spinors and both orders of the external fields on the quark line.
For two incoming gluons add the commutator exchange. We differentiate
these Born terms before contracting the color indices. The single
generator has total norm 4. With two gluons the tensors
$T^aT^b,T^bT^a$ have norm $16/3$ and mutual contraction $-2/3$.
The third tensor $\delta^{ab}\mathbf{1}$ has contraction 4 with
each tree tensor. We include this component when applying the color
correlations. The top phase conventions are [the same as for neutral
bosons](../neutral-charged-madloop/). The [top table](top.csv)
keeps the linear, complex and physical absorptive conventions.

The [EW](ew-subtractions.csv) and [QCD](qcd-subtractions.csv)
tables separate the bare virtual coefficients, massive local shifts
and rational contribution. The [EW](ew-checks.csv) and
[QCD](qcd-checks.csv) checks give the largest fixed-spin residuals
normalized by the Born spin average, summing colors in both. They
test the separate tree and pole calculation and the Ward identity
on the incident gluon. For the virtual photon pole use the charged
external pair formula of the [weak current tests](../charged-current-boson-madloop/).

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

## Real-rate check

[The full comparison](longitudinal.csv) saves the Born square, all pole
coefficients and the full finite interference at each W and gluon spin twice.
The raw columns use real pole counterterms in the linear gauge, with
no absorptive transfer. They include the ordinary real subtractions.
The subtraction tables separately retain the MadLoop terms before
those subtractions. The remaining columns use the physical top
prescription after the absorptive transfer.
[The replay test](../charged-boson-madloop/spincheck.py) requires
exact equality of the Born, pole and real finite columns for every
spin. [The summary](longitudinal-checks.csv) gives maximum absolute
changes at each point. The spin-summed real virtual rates therefore
do not depend on this imaginary-part prescription.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md), Python
with mpmath and absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/gluon-quark.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/gluon-quark-madloop/quarks.py" "$MG5" "$UFO"
~~~

Append `--reuse` to rebuild existing exports or `--replay` to read
the saved records. The local archive is
`tests/results/gluon-quark-mg/gluon-quark-madloop-raw.zip`.
A new calculation does not require any cache.
