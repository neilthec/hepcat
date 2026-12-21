# Signed electroweak comparison for a final W pair

[pairs.py](pairs.py) evaluates the one-loop Feynman reference independently
of both HEPCAT and MadLoop. The seven initial states are \(AA,AZ,Ah,ZZ,Zh,hh\)
and \(W^+W^-\). Use zero widths, the real pole shifts and Thomson coupling,
diagonal flavor mixing and the masses of model 1 throughout. We include all
fermion generations, both charged-current directions, the virtual photon,
and neutral and charged bosons.

The [linear](reference.csv) and [circular](circular.csv) tables each
contain 918 spin choices at \(\sqrt{s}=300,500,800\) GeV with
\(\cos\theta=0.3,-0.4,0.27\), respectively, at \(\mu=M_Z\). For each
ordered pair, the first incident particle travels along \(+z\). The outgoing
\(W^+\) is in the \(xz\) plane, along
\((\sin\theta,0,\cos\theta)\). Both outgoing particles use the same
transverse basis \(t=(\cos\theta,0,-\sin\theta)\) and \(y\). Each
longitudinal state points along its own momentum. Incoming transverse axes
are \(x,y\). For circular polarization use
\((-H x \pm i y)/\sqrt{2}\) or \((-H t\pm i y)/\sqrt{2}\), with the sign
of \(i\) in leg order \(-,+,+,-\) and \(H=\pm1\). CSV helicities are
doubled. The [averages](averaged.csv) give \(\sum |B|^2\) and
\(2\sum B^*V\) divided by the number of incident spins. The complex
interference retains the absorptive part for comparison. These are virtual
terms only, before real radiation and subtraction.

## Calculation

We use the background-field Feynman rules of [Denner, Dittmaier and
Weiglein](https://arxiv.org/abs/hep-ph/9410338) with quantum gauge
parameter one and physical projectors between subamplitudes. For a
fermion loop follow each allowed arrow around the ordered vertices.
The propagating numerator is a two-component momentum matrix or its
adjugate for equal chirality, and the fermion mass for a change of
chirality. A W changes the member of the doublet and couples only to
the left spinor. A Higgs vertex changes chirality. This gives the
closed traces in [the two-component box calculation](../gluon-boson-reference/).
Only the metric coefficient of the two-point rank-two term needs its
dimensional correction. That coefficient at the UV pole is
\((m_1^2+m_2^2-s/3)/4\). In a triangle an adjacent pair of contracted
momenta brings \(2-D\) at a vector and \(D\) at a scalar. The
resulting finite correction is respectively minus one and minus half
the associated projected UV coefficient. The four-point local term
uses the angular trace at rank four.

For bosons the reference builds the quadratic operator in the real
adjoint and real Higgs representations, then changes to charge
eigenstates. For an external vector with incoming momentum \(p\),
polarization \(a\) and generator \(T\), the orbital entry on a
quantum line with momentum \(k\) is \(T(2k+p)\cdot a\).
For a quantum vector the additional spin entry is
\(2T(p\otimes a-a\otimes p)\), with the metric on the second slot.
A two-vector insertion uses the anticommutator in the orbital entry
and the commutator in the spin entry. The vector and scalar entries
are connected by the differentiated Higgs background. The tests
compare the neutral insertions with [the separate neutral
implementation](../neutral-boson-reference/). In the cyclic trace we
include the two ghosts with weight \(-2\) and keep \(D-4\) times the
orbital vector trace until after extracting its UV coefficient. There
is a factor \(1/2\) for the real fields. The two charged orientations
are summed explicitly.

The calculation includes the four-point vertex, vertex corrections
on each side of the three exchanges, the transverse and longitudinal
two-point insertions, neutral mixing, parameter shifts and external
residues. For the W residue the bubble with a photon cannot be
differentiated by sampling across the threshold. Writing \(w=M_W^2\),
the analytic derivative at the shell is
\[
 B_0'(w,0,w)=-\frac{\Delta_{\rm IR}+2+\log(\mu^2/w)}{2w},\qquad
 \Delta_{\rm IR}=\frac1{\epsilon_{\rm IR}}-\gamma_E+\log(4\pi).
\]
We use its local expansion to compute the tensor derivative. The
remaining terms use a symmetric derivative with two step sizes. We
also continue the spin components of \(hWW\) to the three pole masses
and compare with the [independent unitary-gauge
calculation](../closed-hvv-reference/).

## Checks

With all charged momenta incoming, set \(r_{ij}=p_i\cdot p_j/w\)
and \(Q_i=\pm1\). For \(n\) charged legs the IR coefficient divided
by the tree is
\[
 \frac{2e^2}{16\pi^2}\left[
 -\frac{n}{2}-
 \sum_{i<j}Q_i Q_j
 \frac{\operatorname{acosh}|r_{ij}|-i\pi\,\Theta(r_{ij})}
      {\sqrt{1-r_{ij}^{-2}}}\right].
\]
The largest UV, soft and loop-routing residuals were
\(3.10\,10^{-14}\), \(1.99\,10^{-15}\) and \(1.23\,10^{-14}\)
in units of the tree spin norm. The \(hWW\) closure error was below
\(1.66\,10^{-14}\).

The on-shell W has open decay channels. In [the Ward
diagnostic](ward.csv) we replace a photon polarization by its
momentum divided by the photon energy. With real shifts the
absorptive remainder reaches \(2.24\,10^{-2}\) in the same units.
We repeat the diagnostic at fixed external kinematics and couplings,
restoring the discarded imaginary pole shift on the exchanged W.
This adds \(i\,\operatorname{Im}\Sigma_T(w)\,\partial K_W/\partial w\)
to its exchange factor \(K_W\), including the derivative of its
longitudinal projection. The residual then falls below
\(3.08\,10^{-15}\). The real circular-spin interference is unchanged.
The amplitude files retain the original real-shift prescription.

## Replay

Run from the repository root with Python 3, NumPy, mpmath, SymPy,
gfortran, CMake and MadGraph's copy of COLLIER.

~~~sh
r=tests/checks/charged-boson-reference
w=tests/results/charged-boson-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../gluon-boson-reference/box.f90" \
  "$r/../neutrino-boson-reference/moments.f90" "$r/../neutral-charged-reference/ir.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/box.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-reference/tensor.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/triangle.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/pairs.py" "$w" "$w"
for file in reference circular averaged ward; do
  cmp "$r/$file.csv" "$w/$file.csv"
done
~~~

The byte comparison assumes matching local compiler and library versions.
