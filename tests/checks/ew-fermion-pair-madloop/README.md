# Closed fermion loops in charged-lepton annihilation to a top pair

These fixtures compare the signed, spin-averaged interference for
$\ell^-\ell^+\to t\bar t$ at one loop. MadLoop generates the unrenormalized
Feynman diagrams and local rational terms in Feynman gauge. A separate
calculation supplies the real on-shell counterterms. The two contributions
are stored separately. This is a check of the closed-fermion part of the
electroweak correction. It excludes open-line photon and weak corrections,
gauge and scalar loops, QCD, real emission and top decays.

## Inputs and normalization

`photon.csv` uses a photon at Born level and a photon self-energy insertion
with all nine charged fermions. `neutral.csv` includes the photon, chiral
$Z$, neutral Goldstone and Higgs at Born level. It uses the coherent sum of
all closed-fermion insertions, including both orders of the mixed exchanges,
three massless neutrinos and all nine massive charged flavors.

Both tables use $e=0.31333$, $\sin\theta_W=0.474$, $M_W=80.385$,
$M_h=125$, $m_t=172.5$ and $\mu=M_Z=M_W/\cos\theta_W$ in GeV.
All widths are zero. The mixing matrix is the identity. The masses,
including the light quark masses, are read from model 1 by the
[massive-beam helper](../ew-charged-pair-madloop/physical.py). The Yukawa
masses equal the pole masses. We interpret the input charge in the Thomson
scheme. No HEPCAT amplitude, loop function or numerical answer is read.

| Channel | Incoming mass (GeV) | Closed lepton loops |
| --- | ---: | --- |
| `et` | 0.0005 | Model 1 |
| `mt` | 0.105 | Model 1 |
| `lt` | 1.777 | Model 1 |
| `xt` | 35 | Replace the electron mass and Yukawa mass by 35 GeV |

The letters `m` and `l` denote muon and tau beams. The driver interchanges
charged-lepton labels, including the internal masses, to preserve the full
mass spectrum. The `xt` rows are an artificial diagnostic. Their larger
Yukawa coupling makes the Higgs and longitudinal contributions easier to
resolve.

The 21 points per beam use $\sqrt{s}=400,500,750$ GeV and
$\cos\theta=-0.79,-0.64,-0.30,0,0.30,0.64,0.79$ from the incident
negative lepton to the outgoing top. `energy` and `mu` are in GeV. The
remaining numerical columns after `mu` are dimensionless. `born` is the
tree square. The loop columns give $2\,\mathrm{Re}(B^*V)$ with MadLoop's
common pole factor removed. They include couplings, the incoming spin
average $1/4$ and the final spin and color sums. No flux or phase space
is applied.

* `double_pole`, `bare_pole` and `bare_finite` come from MadLoop.
* `ct_pole` and `ct_finite` are the independently computed subtractions.
* `renormalized_pole` and `finite` sum the corresponding columns.

## Independent generation

`closed.py` builds two private models from [the electroweak UFO and
MG5_aMC 3.8.1](../sm-loop-madloop/README.md). It retains the neutral
fermion couplings and the native two-point rational terms. The filter
`n==2` selects closed bubbles. The stock UFO makes massless light-flavor
assumptions in its electroweak UV terms, so those terms are excluded.
The private models avoid a color-index simplification error in the
standalone export by representing each quark as three identical color
singlets. The loop trace then supplies three copies. The original rational
terms already contain $N_c$ and enter only once per flavor. The final
top color multiplicity is restored separately.

MadLoop reports 1 Born, 9(+12) loops and 9 rational terms for the photon
sample. For the neutral sample it reports 4 Born, 145(+194) loops and
57 rational terms. The numbers in parentheses count equivalent loops.
The standalone probe uses CutTools in quadruple precision and all
helicities. After initialization, the OneLOop on-shell threshold is set
to $10^{-9}$ GeV$^2$, below the electron squared mass. The driver requires
status 120 and repeats the calculation with reversed propagator order.

## Real on-shell subtractions

`subtraction.py` integrates the real one-parameter moments at 45 decimal
digits by splitting the quadratic into its roots and integrating the two
logarithms. For $a=m_1^2$, $b=m_2^2$ and $Q$ the momentum squared, the
moments are

$$
 I_j=\int_0^1 x^j\left[\Delta-
 \log\left|\frac{(1-x)a+xb-x(1-x)Q}{\mu^2}\right|\right]\,dx,
 \qquad j=0,1,2.
$$

For equal masses write $A_0(a)=a[\Delta+1+\log(\mu^2/a)]$. With
$C=1/(16\pi^2)$ and $y_f=e m_f/(2s_W M_W)$, each fermion contributes

$$
 \frac{\delta e}{e}=\frac{2}{3} N_c C e^2 Q_f^2
  [\Delta+\log(\mu^2/a)],\qquad
 \delta M_h^2=-4N_c C y_f^2[A_0(a)+(2a-M_h^2/2)I_0(M_h^2)].
$$

Only charged species enter these two expressions. For
$v_f=e(T_3/2-Q_f s_W^2)/(s_W c_W)$ and $a_f=-eT_3/(2s_W c_W)$ we use

$$
 \delta M_Z^2=8 N_c C
 \left[(v_f^2+a_f^2)M_Z^2(I_1-I_2)-a_f^2 m_f^2 I_0\right]_{Q=M_Z^2}.
$$

The mass counterterm for the charged vector uses each weak doublet,
with the upper member first,

$$
 \delta M_W^2=\frac{N_c C e^2}{s_W^2}
 \left[2M_W^2(I_1-I_2)-a I_0-(b-a) I_1\right]_{Q=M_W^2}.
$$

The derivative of the Born square under these input changes includes
the shift of $s_W^2=1-M_W^2/M_Z^2$. There are no open-fermion wave
corrections in this subset. Explicit tadpoles cancel against the one-point
counterterm. In Feynman gauge the neutral Goldstone denominator also
receives the mass insertion $\delta m^2=-4\sum_f N_c C y_f^2 A_0(m_f^2)$
in $s-M_Z^2-\delta m^2$. The pole and finite derivatives are evaluated
separately.

## Controls

The driver checks the Born square, both pole coefficients and the
renormalized finite interference. For the pure photon case the latter
divided by the Born square must equal

$$
 \frac{2\alpha}{3\pi}\sum_f N_c Q_f^2
 \left[-\frac53-4r+(1+2r)\beta\log\frac{1+\beta}{1-\beta}\right],
 \qquad r=\frac{m_f^2}{s},\quad\beta=\sqrt{1-4r}.
$$

All sample energies lie above the top threshold. A second control
evaluates the neutral self-energies at $s$ using the same moment
integrals as the counterterms. It combines the longitudinal sector
before taking the interference. The longitudinal Born term $-y_\ell y_t$
receives the relative correction

$$
 \frac{\Sigma_L(s)}{M_Z^2}
 =-\frac{8C}{M_Z^2}\sum_f N_c a_f^2 m_f^2 I_0(s).
$$

In this form the tadpole has already canceled. The control and the
MadLoop comparison share the input counterterms. The bare loops and
the treatment of the longitudinal terms differ. Neither control is
used to adjust the tabulated results.

The largest absolute differences in units of the Born square were
$1.61\times10^{-16}$ or less for the photon control and
$3.38\times10^{-17}$ or less for the neutral control. The double
poles vanished. The residual single poles were below $1.24\times10^{-17}$
in the same units. The reversed reduction reproduced every coefficient.
For `et` and `xt`, recalculating the bare and counterterm contributions
at $\mu=2M_Z$ changed their sum by less than $3.66\times10^{-17}$ of
the Born square. The driver requires the residuals to be smaller than
$5\times10^{-12}$ to leave room for compiler differences.

## Regeneration

Use the [same MG5_aMC and UFO installation](../sm-loop-madloop/README.md)
as the other electroweak checks, Python 3.9 or newer with NumPy and
mpmath, a C++ compiler, GNU Fortran and Make. Start from the repository
root with absolute paths without spaces.

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results
work=$(mktemp -d "$root/tests/results/ew-closed.XXXXXX")
cd "$work"
python3 "$root/tests/checks/ew-fermion-pair-madloop/closed.py" "$MG5" "$UFO"
```

The two CSVs are written in the temporary directory. Use `--reuse` in
that directory to rerun the probes without regenerating the exports.
