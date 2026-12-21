# Complete virtual electroweak hh scattering in MadLoop

[scalar.py](scalar.py) computes the signed one-loop amplitude for
$hh\to hh$ with [model 1](../../../models/vars1.mdl) masses, the
Thomson charge, unit quark mixing and zero widths. The three energies
are 300, 500 and 800 GeV. We include both signs of each scattering
cosine and scales $M_Z$ and $2M_Z$. This samples both sides of the
top threshold.

## What is calculated independently

[MadLoop](https://arxiv.org/abs/1103.0621) in MG5_aMC 3.8.1 generates
the four Born terms, 750(+21) loops and 100 local rational terms.
We use the complete electroweak model in Feynman gauge. As in the
[charged decays](../charged-decay-madloop/), the reference uses a
private UFO copy with the stock massless-light-fermion UV terms
removed. The generation here used the private name Portal. The script
uses the equivalent FullDecays copy. It retains every loop and
rational term. The counterterms below are a separate calculation
for massive fermions. No HEPCAT amplitudes enter the reference.

The [probe](../fermion-madloop/hhhh.f) reads the active high-precision
Born and local amplitudes. We record the complex coefficients in
all 159 CutTools groups before the real projection. Dividing by the
common conjugated tree amplitude and adding the local terms gives
the signed virtual amplitude. The code also checks the standard
MadLoop output, including the $1/2$ for identical particles. Thus its
Born and interference entries are $B^2/2$ and $B\,{\rm Re}\,V$.
The [table](hhhh.csv) gives $B$ and $V$ without any final-state factor.

## On-shell variation

Set $H=M_h^2$, $W=M_W^2$, $Z=M_Z^2$, $K=-3H/v^2$,
$X_j=3HK/(j-H)$ and $B=K+\sum_{j=s,t,u}X_j$. We use the
[bosonic shifts](../ew-reference/), [closed-fermion shifts](../ew-fermion-pair-madloop/subtraction.py)
and [external scalar residue](../charged-decay-madloop/decay_shifts.py).
Writing $a=(\delta H+\delta t/v)/H$, the real variation is

$$
\delta B=K(a-2\delta v/v+2\delta Z_h)+
 \sum_{j=s,t,u}X_j\left(2a-2\delta v/v+2\delta Z_h+
 \frac{\delta H}{j-H}\right).
$$

Here $A(x)=x[\Delta+1+\log(\mu^2/x)]$ with the usual dimensional
pole $\Delta$. The condition of vanishing renormalized tadpole gives

$$
16\pi^2 v^2\,\delta t/v=-(D-1)[2WA(W)+ZA(Z)]
-\tfrac12H[3A(H)+2A(W)+A(Z)]+4\sum_f N_c m_f^2 A(m_f^2).
$$

We retain the finite product of $D-4$ with the UV pole.
The table separates the bare terms, including rational terms, from
the real variation. The largest residual pole is below $8\times10^{-17}$.
The two CutTools reduction orders agree. Changes under reflection
or scale variation are below $1.4\times10^{-16}$.

## Reproduction

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md),
Python with mpmath, and absolute paths MG5 and UFO. Start at the
repository root.

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/closed-hhhh.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/closed-hhhh-madloop/scalar.py" "$MG5" "$UFO"
~~~

Use `--reuse` to rebuild the probe in an existing generated project
or `--replay` for the four saved runs. The local cache
`tests/results/closed-hhhh-mg/closed-hhhh-madloop-raw.zip`
also keeps the initial diagnostic with the inactive double-precision
Born buffer. Only the four runs with the active buffer enter the table.
Regeneration requires no previous cache.
