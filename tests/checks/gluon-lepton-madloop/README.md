# Loop-induced gluon fusion into lepton pairs

[leptons.py](leptons.py) generates $gg\to\ell^-\ell^+$ and
$gg\to\nu\bar\nu$ for all three generations using the full
[model 1](../../../models/vars1.mdl) charged-fermion masses, zero
widths and diagonal flavor mixing. The first gluon moves along
$+z$. The first daughter has positive $x$. The three points are
$(\sqrt s,\cos\theta)=(110,0.3),(250,-0.4),(500,0.27)$ with energies
in GeV. We use $g_s=1.117$ and the Thomson charge.

The [driver](pair.f) samples the entire MadLoop virtual sum in
MG5_aMC 3.8.1, with 36 loop and 12 rational terms per charged
channel and 12 loop and six rational terms per neutrino channel.
No Born terms are present. Each calculation includes both orders
of the incident gluons and all six quark masses. We use a private
copy of the [MadLoop model](../sm-loop-madloop/README.md).
No HEPCAT amplitude enters the reference.

## Normalization and tests

The [180 physical spin rows](helicity.csv) report twice the physical
helicities followed by the square summed over both incoming colors.
They use $\mu=M_Z$ and CutTools mode 4. The [18 averages](averaged.csv)
divide the sum over spins by $4\times64$. The neutrino pairs have
the single physical final-helicity combination $(-1,+1)$. We retain
all residuals, including the numerically vanishing channels.

The [raw coefficients](coefficients.csv) also include the sterile
slots, a second scale $2M_Z$ and mode 5 with the internal order
reversed. Both modes use the quadruple-precision integrand. The
coefficients $f,a,b$ of $1,1/\epsilon,1/\epsilon^2$ multiply
$\mathrm{Tr}(T^aT^b)=\delta^{ab}/2$ in the MadLoop external spin
convention. The native fixed-spin square retains the $1/64$ initial
color average. We check all three of its coefficients against

$$
 \frac{1}{32}\left(|f|^2,\quad 2\operatorname{Re}(f^*a),\quad
 |a|^2+2\operatorname{Re}(f^*b)\right)
$$

and sum the slots independently against each averaged MadLoop call.
The largest absolute pole coefficient is $5.31\times10^{-33}$.
The neutrino coefficients are below $3.77\times10^{-31}$.
Only equal gluon helicities and equal charged-lepton helicities give
a nonzero result. All other coefficients are below $5.77\times10^{-31}$.
Varying scale and ordering changes the charged fixed-spin squares by
less than $2.89\times10^{-13}$ of the corresponding averaged square.

## Replay

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md) and
absolute paths MG5 and UFO. From the repository root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/gluon-lepton.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/gluon-lepton-madloop/leptons.py" "$MG5" "$UFO"
~~~

Append `--reuse` to recompile the existing exports or `--replay` to
read the 72 raw logs and six spin lists. The local archive is
`tests/results/gluon-lepton-mg/gluon-lepton-madloop-raw.zip`.
Regeneration works without a cache.
