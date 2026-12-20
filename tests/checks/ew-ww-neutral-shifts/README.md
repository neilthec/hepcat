# Independent neutral exchange check for W pair production

The [table](reference.csv) gives the signed amplitudes for the neutral
two-point insertions and the on-shell shifts multiplying the
$\gamma,Z,h$ exchange in $e^-e^+\to W^-W^+$. The tables for
[charged exchange](../ew-ww-current-reference/README.md) and
[closed fermion loops](../ew-ww-reference/README.md) cover separate terms.
This test excludes the proper three-point vertices and boxes.

The calculation uses the independent bosonic
[Feynman diagrams](../ew-reference/unitary.py) and the open-lepton
[self-energies](../ew-pair-weak-reference/shifts.py) in the unitary
prescription. It reads model 1 and uses the Thomson charge, real
on-shell subtractions, zero widths and $\mu=M_Z$. It requires no
HEPCAT amplitude, loop library or generated code.

## What is varied

Set $w=M_W^2$, $z=M_Z^2$ and $h=M_h^2$. In the center-of-mass frame
the elementary $W^-W^+$ current has zero time component. The test
verifies this for each polarization. Only the transverse part of
the two-point function enters the vector exchange. For incoming
chirality $i$, define $t_L=-1/2$ and $t_R=0$. The coefficient of
the contraction of the incident spinors with the W current is

$$
 (1+\delta Z_i)(1+\delta Z_W)
 \begin{pmatrix}-e & g(t_i+s_W^2)/c_W\end{pmatrix}
 \begin{pmatrix}
 s+\Sigma_{AA}(s) & \Sigma_{AZ}(s) \\
 \Sigma_{AZ}(s) & s-z+\Sigma_{ZZ}(s)
 \end{pmatrix}^{-1}
 \begin{pmatrix}e\\g c_W\end{pmatrix}.
$$

Inverting before differentiation counts both orientations of the mixed
insertion. The field shifts on internal lines cancel between the
endpoints and the inverse. The corresponding coefficient of the scalar
spinor product times the W polarization product is

$$
 \sqrt{(1+\delta Z_L)(1+\delta Z_R)}(1+\delta Z_W)
 \frac{m_e g}{2\sqrt{w}}\frac{g\sqrt{w}}{s-h+\Sigma_{HH}(s)} .
$$

For each Laurent coefficient multiply all the shifts and insertions in
one group by a common variation parameter. Take the derivative at zero
holding the external momenta, spinors and polarizations fixed.

* `bosonic` varies $e,w,z,h$, the two-point insertions and the two external
  W residues. For every trial value recompute $c_W=\sqrt{w/z}$,
  $s_W=\sqrt{1-c_W^2}$ and $g=e/s_W$. The W mass and field shifts
  include the photon loop.
* `external` varies the lepton field factors and the mass in the
  Yukawa coupling. The photon part is evaluated from the massive
  on-shell bubble and slope. Separately check
  $\delta m_e/m_e=-e^2(3\Delta_{\rm UV}+4+3\ln(\mu^2/m_e^2))/(16\pi^2)$
  and $\delta Z_e=\delta m_e/m_e+
  2e^2(\Delta_{\rm UV}-\Delta_{\rm IR})/(16\pi^2)$ for this part.

The program takes symmetric differences at $10^{-15}$ and $10^{-18}$
using 55 decimal digits and checks agreement before contracting with the
binary64 external spinors. For both groups separately the infrared
coefficient must equal $-2e^2 B_s/(16\pi^2)$, where $B_s$ includes
only the three neutral exchanges. Poles remain in this partial result.

## Table and reproduction

The first seven columns use the [same grid and helicity
conventions](../ew-ww-current-reference/README.md). The physical beam
`e` uses $m_e=0.0005$ GeV, and `x` sets $m_e=35$ GeV throughout,
including the scalar coupling. The `born` column here is $B_s$.
For each shift group the columns give the UV coefficient, real and
imaginary finite parts, then the IR coefficient. The overall $i$ is
removed. No spin average or phase space factor is included.

With Python 3, NumPy, mpmath and SymPy, run from the repository root

```sh
r=tests/checks/ew-ww-neutral-shifts
b=tests/results/ew-ww-neutral-shifts
mkdir -p "$b"
python3 -B "$r/neutral.py" "$b/reference.csv"
cmp "$r/reference.csv" "$b/reference.csv"
```

The last digits may differ between systems.
