# Incident W bosons and outgoing fermion pairs

[currents.py](currents.py) is an independent two-component Feynman
calculation. It reads the model-1 masses and couplings and uses the
[neutral-current fermion reference](../neutral-charged-reference/)
and [boson reference](../charged-boson-reference/) for the elementary
rules. No production amplitudes or MadLoop results are read. We use
dimensional regularization, zero widths, the Thomson charge, diagonal
flavor mixing and real on-shell shifts.

## Tables and phases

For each \(W^+A,W^+Z,W^+h\) beam, the three lepton and three quark
doublets give \(\nu_i\ell_i^+\) and \(u_i\bar d_i\) final states.
The negative W beams give \(\bar\nu_i\ell_i^-\) and
\(\bar u_i d_i\). For a \(W^+W^-\) beam all twelve species are
included as \(f\bar f\). The first beam moves along \(+z\) and
the first outgoing particle moves along \(n=(\sin\theta,0,\cos\theta)\).
The incident energies in the center-of-mass frame are determined with
both beam masses. The grid \((\sqrt{s},\cos\theta)\) in GeV is
\((300,.3),(500,-.4),(800,.27)\). Replace 300 by 400 for
\(t\bar t\). Set \(\mu=M_Z\) throughout.

The [linear](reference.csv) and [circular](circular.csv) tables contain
2,997 EW and 1,944 QCD spin projections each, for 48 distinct channels.
For a fixed spin, let \(B\) be the tree and \(V\) the virtual
coefficient. Each row gives the complex tree, IR pole and
finite virtual coefficient. The EW part includes photons.
The QCD part is the gluon correction to the open quark line. The tree
is repeated in both sectors. The color tensor for quarks is a single
Kronecker delta. Thus the interference per circular spin, summed over
colors, is \(2N_c B^*V\). Sum the physical outgoing spins and average
over the incident spins only. These virtual terms precede real emission.

The two incident spinors use the [boson conventions](../charged-boson-reference/).
Let \(c=\cos(\theta/2),d=\sin(\theta/2)\). For the positive W and
W pair cases the columns at either end of the fermion line use
\((-d,c)\) at negative helicity and \((c,d)\) at positive helicity,
with the two chiral weights in the [charged-pair
reference](../charged-pair-full-reference/). For the negative W cases,
rotate these by \(\pi\) about \(y\), obtaining \((-c,-d)\) and
\((-d,c)\), respectively. The first outgoing spin then belongs to
the antifermion. Only the allowed neutrino helicity is tabulated.
Its opposite is checked for zero. As a phase and crossing check,
we calculate the two charges separately and test
\[
 V_-(-h_1,-h_2,-h_3,-h_4)=
 -h_3 h_4(-1)^{N_L}V_+(h_1,h_2,h_3,h_4)
\]
with doubled helicities, where \(N_L\) counts longitudinal vectors
and excludes the scalar. This check retains the absorptive part.

## Summation and tests

Follow the fermion arrow from the antifermion column. For each
background insertion on the internal fermion or boson, propagate its
charge and mass independently. A W changes the doublet member.
A two-field insertion on the boson is included in addition to the
ordered single insertions. The chiral endpoints retain both masses
of the doublet in their scalar couplings. The remaining contributions
are the corrected tree exchanges, including both vertices, the full
two-point term, field rotations, parameter variations and external
residues. Vector traces and contractions include their local
dimensional corrections before UV cancellation.

For the soft check let \(q_i\) be charges in incoming order, with
\(p_i\) the corresponding signed momenta. Set
\(r_{ij}=p_i\cdot p_j/(m_i m_j)\). For QED the coefficient of
\(\Delta_{\rm IR}=1/\epsilon_{\rm IR}-\gamma_E+\log(4\pi)\)
relative to the tree is
\[
 -\frac{e^2}{16\pi^2}\left[
 \sum_i q_i^2+2\sum_{i<j}q_iq_j
 \frac{\operatorname{acosh}|r_{ij}|-i\pi\,\Theta(r_{ij})}
 {\sqrt{1-r_{ij}^{-2}}}\right].
\]
Use just the two outgoing charges \(1,-1\) and replace \(e^2\)
by \(C_F g_s^2\) for QCD. The numerical comparison is made directly
on the amplitude so it also tests suppressed Born spins.

The primary tables use real pole shifts with the quantum fields
in Feynman gauge and physical background vector exchange. For an
on-shell top pair or a single top we include [linear](physical-top.csv)
and [circular](physical-top-circular.csv) projections in the
physical-vector real-residue convention, applying the [independent
top phase transfer](../neutral-charged-reference/) at each top
endpoint. The [complex top diagnostic](complex-top.csv) instead
retains the absorptive mass and residue shifts for every top Yukawa,
exchanged top and external top spinor, including \(W^+W^-\to b\bar b\).

In [ward.csv](ward.csv) replace the photon polarization by its
momentum divided by the photon energy. The primary real shifts can
leave an imaginary part whenever the incident W or outgoing top can
decay. For this diagnostic combine the complex top correction with
\(i\operatorname{Im}\Sigma_T(M_W^2)\,\partial K_W/\partial M_W^2\)
on the exchanged W, at fixed couplings and external momenta. Both
results are retained. The last column is the largest real shift in
\(B^*V\) per spin-summed tree square.

The 4,941 spin and coupling choices gave a maximum absolute CP
difference of \(2.33\,10^{-14}\). In units of the tree spin norm
the UV, IR and rerouting residuals were below \(1.56\,10^{-14}\),
\(6.21\,10^{-14}\) and \(3.37\,10^{-13}\). At 800 GeV,
\(W^+A\to t\bar b\) gives a photon replacement as large as 0.6064
in these units with the real shifts. Including the absorptive
diagnostic gives a largest replacement below \(1.09\,10^{-13}\)
over all channels and both coupling orders, and leaves the real
interference unchanged.

## Replay

Run from the repository root with Python 3, NumPy, mpmath, SymPy,
gfortran, CMake and MadGraph's copy of COLLIER.

~~~sh
r=tests/checks/charged-current-boson-reference
w=tests/results/charged-current-boson-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../gluon-boson-reference/box.f90" \
  "$r/../neutrino-boson-reference/moments.f90" "$r/../neutral-charged-reference/ir.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/box.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-reference/tensor.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/triangle.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/currents.py" "$w" "$w"
for file in reference circular physical-top physical-top-circular complex-top ward; do
  cmp "$r/$file.csv" "$w/$file.csv"
done
~~~

Byte comparisons assume matching local compiler and library versions.
