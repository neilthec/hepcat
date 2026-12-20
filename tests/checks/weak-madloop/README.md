# Unequal-mass charged-current QCD checks

MadLoop evaluates the signed virtual interference for $W^+\to t\bar b$
and $t\to bW^+$ separately. These two decay regions probe the same
charged current with different kinematics. For $W^+\to t\bar b$ the
top mass is lowered below threshold solely to open this decay. The
sample with $m_t=173$ and $m_b=4.7$ in the second channel uses the
original model masses. All widths vanish.

## Reproduction

From the HEPCAT root, specify the absolute path to MG5_aMC 3.8.1 with
CutTools and a Fortran compiler.

~~~sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
mkdir -p tests/results/weak-ml
cd "$(mktemp -d tests/results/weak-ml/run.XXXXXX)"
python3 "$root/tests/checks/weak-madloop/generate.py" "$MG5"
~~~

The script shares the local MG5 installation and output helpers in
`../open-madloop/reference.py`. It uses the unmodified `loop_sm-no_widths`
model in a private scratch copy of MG5. The standalone generation commands are

~~~text
generate w+ > t b~ [virt=QCD]
add process t > b w+ [virt=QCD]
~~~

The script writes `virtual.csv`, the input cards, build logs and raw
outputs in the working directory. Omit the MG5 argument to repeat the
scan on the existing build. Only the QCD correction enters this check.
The script uses no HEPCAT input.

## Conventions

All masses and scales are in GeV. We set $|V_{tb}|=1$,
$1/\alpha=132.507$, $G_F=1.16639\times10^{-5}\,\mathrm{GeV}^{-2}$,
$M_Z=91.188$ and $M_W=80.41900244575616$ from the electroweak inputs.
We vary both pole masses and their Yukawa mass entries together.
The renormalization scale $\mu$ is half, one or twice the mass of the
decaying particle. Each evaluation uses $\alpha_s=0.118$.
The same on-shell quark and 't Hooft-Veltman conventions apply as for
the [neutral currents](../open-madloop/README.md).

`wtb` denotes the W decay and `tbw` the top decay. `born` is the
tree amplitude squared with all final spins and colors summed.
The initial divisor is 3 for the W and $2\times3=6$ for the top.
No phase space or flux is included. The final states are distinguishable.

`raw_double`, `raw_single` and `raw_finite` are the UV-renormalized
$\epsilon^{-2}$, $\epsilon^{-1}$ and finite terms of
$2\,\mathrm{Re}\,\overline{\mathcal M_0^*\mathcal M_1}$. They
correspond to `ANS(3,0)`, `ANS(2,0)` and `ANS(1,0)` in
`SLOOPMATRIX_THRES`. The last three columns divide those entries by
$\texttt{born}\,\alpha_s C_F/(2\pi)$ with $C_F=4/3$. This checks
the interference and leaves the independent imaginary part untested.

The integration and real radiation are separate. Here the only
sampling is over masses and scales. The driver runs without helicity or
loop filters. We use unmodified CutTools mode 1 in double precision and
repeat each two-body decay with a different orientation. The two polar
cosines of the first daughter are 0.6 and $-0.3$.
Across the 18 rows the largest rotation difference was
$1.69\times10^{-13}$, using $|x-y|/\max(1,|x|)$ on each native entry.
The table retains the first orientation.

## Resolved real emission

The companion test generates the real trees in MadGraph using
`generate w+ > t b~ g` and `add process t > b w+ g`. It uses the same
inputs and initial averages as the virtual test. The two parts can be
run independently. From the repository root with `MG5` set as above,

~~~sh
root="$PWD"
mkdir -p tests/results/weak-real-ml
cd "$(mktemp -d tests/results/weak-real-ml/run.XXXXXX)"
python3 "$root/tests/checks/weak-madloop/real.py" "$MG5"
~~~

The `real.csv` channel names are `wtbg` for the W decay and `tbwg`
for the top decay. `born` is the full three-body tree amplitude squared
with the strong coupling included. The columns $x$ and $y$ in
$\mathrm{GeV}^2$ are
\[
x=2p_b\cdot k,\qquad y=2p_t\cdot k.
\]
Here $k$ is the outgoing gluon momentum, $p_b$ is the outgoing bottom
or antibottom momentum, and both quark momenta in these invariants
are taken as outgoing. Thus $y>0$ in W decay and $y=-2m_t E_g<0$ in
top decay. The numerical MadGraph call itself uses ordinary physical
incoming and outgoing momenta.

For each mass pair we take three gluon energies in the parent rest
frame, $E_g/E_g^{\rm max}=0.18,0.43,0.77$ with
$E_g^{\rm max}=[M^2-(m_1+m_2)^2]/(2M)$ for parent mass $M$ and
daughter masses $m_1,m_2$. In the rest frame of the two massive
daughters, the angle between the bottom or antibottom and gluon
has cosine $0.33,-0.64,0.12$. This gives 27 resolved points per
decay. The entries contain no phase-space weights or subtraction terms.
