# Charged-current production of a quark pair

[semileptons.py](semileptons.py) is an independent Feynman check of
\(\nu_i\ell_i^+\to u_j\bar d_j\) and \(\bar\nu_i\ell_i^-\to\bar u_j d_j\)
for all nine generation pairs. We use two-component spinors and
the real mass shell of each model-1 fermion, including the top.
The widths vanish, the flavor matrix is diagonal and the charge is
fixed in the Thomson limit. We use real on-shell mass and residue
shifts and the unitary-gauge contraction of massive vector lines.
The scalar integral library COLLIER is shared with HEPCAT.
Neither HEPCAT nor MadLoop supplies amplitude or subtraction data here.

## Reading the tables

[ew.csv](ew.csv) contains 576 signed virtual electroweak amplitudes,
including photon exchange. [qcd.csv](qcd.csv) contains 576 signed
virtual gluon corrections to the same tree amplitudes. Count the
tree once. The labels are the generation of the incident charged
lepton and the flavor of the outgoing up-type quark. Uppercase
labels denote the negative W channel. The neutral incident particle
is first in both channels and travels along \(+z\). The final
up-type particle is third. Its angle relative to this axis gives
\(\cos\theta\), with positive \(x\) in the scattering plane. We take
\((\sqrt s,\cos\theta)=(500,0.4),(800,-0.27)\) and \(\mu=M_Z,2M_Z\)
at both points in GeV.

The four spin labels give twice the physical helicities, followed
by the real tree, the complex coefficient of the remaining pole
\(1/\epsilon-\gamma_E+\log(4\pi)\) and the complex finite coefficient.
Each entry is for a single matching color. For the averaged complex
interference multiply by \(2B^*\) times three, sum over spins and
divide by two to average the charged beam. The virtual part needs
real radiation for a finite inclusive rate.

## Calculation

Let \(p_1,p_2\) be the incident momenta and \(p_3,p_4\) the final
momenta. For either W charge we use the spatial and temporal
projections of the [leptonic reference](../leptonic-current-reference/).
In each pair, with fermion and antifermion masses \(m,n\), the two
energies are \((s+m^2-n^2)/(2\sqrt s)\) and \((s+n^2-m^2)/(2\sqrt s)\).
The two-component spin states use these separate energies throughout.

At the quark end the proper vertex includes photon, Z and Higgs
exchange between the two internal quarks and both orders of each
of \(W\gamma,WZ,Wh\) with one internal quark. The [charged decay
calculation](../charged-decay-reference/) gives the link contractions
and the open-line residues. The virtual gluon exchange has the
same momentum polynomial as the photon on these two quarks.
In this term we replace \(e^2 Q_u Q_d\) by \(4g_s^2/3\) and use
the gluonic residues of the two quarks.

An electroweak box exchanges one W and one neutral boson. For each
of the two choices of W endpoint on the incident pair, the Z can
connect to either final line. If the neutral boson touches the
charged lepton, a photon or Higgs is also possible. We include all
eight assignments and repeat with loop momentum \(p_1+p_2-k\).
We also rotate the transverse axes in the vertex calculation.

Both charges are computed separately, ordering the fermion first
in the two-component products. We rotate the negative W configuration
by \(\pi\) around the second spatial axis and then relabel the two
spins at each end. With these phases the resulting check of CP is
\[
 V_-(-h_1,-h_2,-h_3,-h_4)=h_1h_2h_3h_4 V_+(h_1,h_2,h_3,h_4).
\]
This equality preserves the absorptive part.

## Soft poles

Take the physical charges with the sign of the incoming charge
reversed. Only \(p_2,p_3,p_4\) are charged. With positive-energy
momenta define
\[
 R_{ij}=\frac{p_i\cdot p_j}{m_i m_j},\qquad
 X_{ij}=\frac{\operatorname{acosh}(R_{ij})-i\pi\delta_{i3}\delta_{j4}}
 {\sqrt{1-1/R_{ij}^2}}\quad(i<j).
\]
The soft predictions relative to the tree are
\[
 -\frac{e^2}{16\pi^2}\left(\sum_{i=2}^4 q_i^2+
 2\sum_{2\le i<j\le4}q_iq_j X_{ij}\right),
 \qquad
 \frac{2g_s^2 C_F}{16\pi^2}(X_{34}-1).
\]
We check these as amplitude identities, avoiding division by a
suppressed Born helicity. The UV, soft, excluded helicity, scale,
routing and CP checks agree to within \(1.04\times10^{-14}\) of
the single-color tree spin norm. The scale variation of each finite
coefficient is \(\log(4)V_{\rm IR}\).

## Replay

Run from the repository root using Python 3, NumPy, SymPy, mpmath,
gfortran and CMake. Choose a fresh binary128 COLLIER build directory.

```sh
r=tests/checks/semileptonic-current-reference
w=tests/results/semileptonic-current-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-weak-lower-reference/moments.f90" \
  "$r/../exchange-pair-reference/pole.f90" -L"$c" -lcollier -Wl,-rpath,"$c" \
  -o "$w/ew-weak-lower-reference.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-current-reference/moments.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/ew-ww-current-reference.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/semileptons.py" "$w" "$w"
cmp "$r/ew.csv" "$w/ew.csv"
cmp "$r/qcd.csv" "$w/qcd.csv"
```

The last two commands check exact replay on the same platform.
Rounding can differ across systems.
