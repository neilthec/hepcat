# Absorptive parts of external fermion residues

The virtual tables in this directory retain the original MadLoop
results and the separately documented **real** on-shell shifts. A
charged fermion heavy enough to decay into its partner and a W also
has an absorptive external residue. The [table](residues.csv) keeps
this contribution separate. Here F denotes the Feynman gauge used
for MadLoop, U the unitary gauge used for the [independent spinor
comparison](../charged-decay-reference/README.md). The
[script](residues.py) computes these numbers from a two-body cut.
It reads neither virtual table.

## Charged-current cut

Set $s=m^2$, $a=n^2$, $w=M_W^2$ for fermion mass $m$ and partner mass
$n$, and put $k=e^2/(32\pi^2 s_W^2)$. Above $m=n+M_W$ let

$$
 B=\operatorname{Im} B_0(s,a,w)
  =\frac{\pi}{s}\sqrt{(s-a-w)^2-4aw},\qquad
 Q=\frac{s+a-w}{2s}B.
$$

Below threshold the cut is zero. The sign corresponds to $-i0$ in the
denominator of the parameter logarithm. $Q$ is the imaginary coefficient
of the external momentum in the fermion momentum integral. Real
one-point functions have dropped out. The derivatives satisfy

$$
 B'=\frac{\pi[s(a+w)-(a-w)^2]}{s^2\sqrt{(s-a-w)^2-4aw}},
 \qquad 2sQ'=B+(s+a-w)B'-2Q .
$$

Write $L,R,S$ for the imaginary coefficients of the left and right
momentum terms and the mass term, respectively, in units of $k$. Then
$\operatorname{Im}\delta Z_L/k=L+s(L'+R')+2m S'$.
Holding the mass in the scalar interactions fixed as we differentiate,

$$
 \begin{aligned}
 L_F&=-(2+a/w)Q,& R_F&=-m^2 Q/w,& S_F&=am B/w,\\
 L_U&=-2Q+B-(s-a)(B-Q)/w,& R_U&=0,& S_U&=0 .
 \end{aligned}
$$

The direct difference is $(s-a-w)B/w-sQ/w$. In the derivative terms
the relation for $Q'$ leaves $sQ/w$, giving

$$
 \operatorname{Im}(\delta Z_L^F-\delta Z_L^U)
     =k\,\frac{s-a-w}{w}\, B.
$$

The imaginary pole mass and right residue differences both vanish.
The script also evaluates the independent [self-energies and
slopes](../ew-pair-weak-reference/shifts.py) including the neutral
contributions. It checks both left residues, their difference and
the two zero differences with absolute tolerance $10^{-30}$.

## Comparing the complex interferences

Only the top cut is open for model 1. The two imaginary left residues
are $-0.007551069585291403$ (F) and $-0.019793995982212174$ (U).
A single external top gives a factor $\delta Z_L/2$ in the amplitude,
so in $2\mathcal{M}_0^*\mathcal{M}_1$ the corresponding imaginary
contribution is $|\mathcal{M}_0|^2\operatorname{Im}\delta Z_L$.
Include each residue on its own side of the comparison. Other common
external factors cancel in this difference. This conversion leaves
the real interference and the infrared poles unchanged. An isolated
unstable external top at zero width is a convention-dependent test.

From the checkout root run

~~~sh
ref=tests/checks/charged-decay-madloop
python3 -B "$ref/residues.py" | cmp - "$ref/residues.csv"
~~~
