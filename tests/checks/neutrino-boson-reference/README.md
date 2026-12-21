# Neutral electroweak bosons to a neutrino pair

These are independent two-component Feynman amplitudes for model 1,
using the physical charged lepton masses, massless neutrinos,
diagonal flavor, zero widths and \(\mu=M_Z\). No HEPCAT or MadLoop
amplitude supplies an input. The [background-field
vertices](../neutral-boson-reference/) use the quantum Feynman gauge of
[Denner, Dittmaier and Weiglein](https://arxiv.org/pdf/hep-ph/9410338#page=26).
The analytic integrations of the tensor moments use COLLIER.

## Spin conventions

The first beam points along \(+z\). The outgoing neutrino lies in the
\(xz\) plane with positive \(x\). The grid \((\sqrt{s},\cos\theta)\)
is \((300,0.3),(500,-0.4),(800,0.27)\) in GeV. The two physical
spinors are
\[
 s^{1/4}(-\sin(\theta/2),\cos(\theta/2)),\qquad
 s^{1/4}(\cos(\theta/2),\sin(\theta/2))^T .
\]
The spin labels of the final pair are \((-1,+1)\). The incident
linear polarizations are \(x,y\) or the longitudinal state along
the momentum of the massive particle. For circular polarization
we use \((-h_1 x-i y)/\sqrt2\) and \((-h_2 x+i y)/\sqrt2\), with
undoubled helicities \(h_i=\pm1\) in this formula. The tables use
doubled helicities. The scalar is h or spin 0.

* [reference.csv](reference.csv) and [circular.csv](circular.csv)
  contain 117 complex loop-induced amplitudes each for AA, AZ,
  Ah and hh. The circular table also gives the fixed-spin square.
* [born.csv](born.csv) and [born-circular.csv](born-circular.csv)
  contain 108 signed ZZ and Zh amplitudes each. The last four
  columns give real and imaginary parts of the Born amplitude \(B\)
  and the renormalized one-loop amplitude \(V\). Use \(2B^*V\) for
  a complex interference.

The amplitudes use a common vertex factor \(-i\) for the neutral
fermion interactions, with positive \(e/(2s_W c_W)\) on a left
neutrino and \(m/v\) on a scalar. There is no spin average.

## Calculation

[neutrinos.py](neutrinos.py) distributes the incoming fields in
both orders on the fermion and boson lines. The routing follows
the internal fermion from the antineutrino and returns on the
opposite line. Each spinor propagator numerator contributes its
momentum matrix or adjugate for unchanged chirality, and its mass
for a flip. The charged scalar endpoint has coupling
\(-\sqrt2\,m_\ell/v\) relative to a positive W endpoint \(g/\sqrt2\).
The relative sign matters on mixed lines. In addition to charged
leptons with W and scalar exchange the calculation includes the
neutral internal states with their allowed mixings. The four-point
boson interactions enter as adjacent insertions. The rank-three
Cartesian moments cover the unreduced numerators. At a vector
vertex the finite metric corrections for insertion on the fermion
and vector are respectively \(-2\) and \(-1\) times their vector
UV poles. For a scalar endpoint each coefficient increases by one.

A tree Z at one end allows an off-shell corrected neutrino vertex
at the other. A neutral three-boson loop can feed the conserved
neutrino current through the Z propagator. We evaluate that contribution
even for two real photons. Their axial current is longitudinal in the
sum and decouples. The scalar source vanishes between the massless
spinors, including in the hh process.

[born.py](born.py) adds both orders of intermediate neutrino exchange
and its self-energy for ZZ. For Zh it includes the full proper hZZ
vertex, the off-shell neutral current and the corrected Z propagator.
The bosonic background calculation includes charged and neutral
vectors, the scalar and Goldstone modes, and ghosts. The chiral
hZZ loop includes the axial mass terms of the rank-two spin trace.
The pole shifts are real. We obtain the external residues and the
mass shifts from the corresponding background two-point functions.
The Thomson and angle parameter shifts come from the [independent
on-shell calculation](../charged-decay-reference/). For the residue
slopes we check two spacings of a sixth-order central difference.

## Controls

The on-shell Z decay vertex agrees with the [independent unitary-gauge
amplitude](../neutral-massive-reference/) within \(1.8\times10^{-15}\)
relative to its tree coefficient, including for the tau partner.
The on-shell [hZZ projections](../closed-hvv-reference/) agree within
\(1.9\times10^{-14}\) of the combined tree norm. To check that
continuation we hold the three invariant squares at their pole values.
The Cartesian tensor polynomial has at most three momentum slots and
two more slots for the continued polarizations. Six real arguments
determine its value at the imaginary momentum \(i\sqrt{M_Z^2-m_h^2/4}\).

For the loop-induced amplitudes the UV, photon Ward and rerouting
checks give a largest residual below \(1.5\times10^{-14}\) of the
largest contributing term. For ZZ and Zh the largest residual of the
UV and rerouting checks is \(1.7\times10^{-14}\) of the tree spin norm.

## Replay

Run from the repository root with Python 3, NumPy, mpmath, SymPy,
gfortran and CMake, using a fresh binary128 build directory.

~~~sh
r=tests/checks/neutrino-boson-reference
w=tests/results/neutrino-boson-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../gluon-boson-reference/box.f90" \
  "$r/moments.f90" -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/box.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-reference/tensor.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/triangle.so"
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -B "$r/neutrinos.py" "$w" "$w"
python3 -B "$r/born.py" "$w" "$w"
for file in reference circular born born-circular; do
  cmp "$r/$file.csv" "$w/$file.csv"
done
~~~

The last comparisons check exact replay on the same machine.
Roundoff may differ on other systems.
