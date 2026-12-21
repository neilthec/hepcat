# Elastic ZZ scattering and Higgs pair production

[elastic.py](elastic.py) computes the on-shell signed tree and one-loop
amplitudes with model 1 parameters. It uses only the independent
two-component Feynman reference routines and COLLIER. In particular,
it reads neither the production amplitudes nor any MadLoop table.

We take the first incident Z along \(+z\) and the first final particle
at polar angle \(\theta\) with positive \(x\) component. Both bases
follow the [neutral-boson comparison](../neutral-boson-reference/).
The [linear](reference.csv) and [circular](circular.csv) tables give
the amplitudes at 300, 500 and 800 GeV with \(\cos\theta=0.3,-0.4,0.27\),
respectively, at \(\mu=M_Z\). The [averages](averaged.csv) give
\(\sum|B|^2/9\) and \(2\sum B^*V/9\), with no symmetry factor for
the two outgoing particles. The IR pole is zero for these processes.
Mass shifts and residues are real, widths vanish, and the charge is
defined in the Thomson limit. The absorptive terms of the loop
amplitude are retained.

For a complete comparison we sum all six cyclic fermion boxes, using
the [two-component traces](../gluon-boson-reference/) including the
local dimensional term. The virtual charged vector, scalar and ghost
loops have the [neutral background insertions](../neutral-boson-reference/).
For a neutral vector or neutral scalar in the loop, two opposite
corners of a box may have different numbers of spin components. The
code keeps the two corner dimensions separate until the trace closes.
The neutral loops carry a factor of one half. The method is the
background-field Feynman gauge of [Denner, Dittmaier and
Weiglein](https://arxiv.org/abs/hep-ph/9410338), with physical vector
projectors between subamplitudes.

For each of the \(s,t,u\) exchanges we correct the left vertex, the
right vertex and the two-point function separately. For a scalar,
the two-point insertion relative to the tree is
\(-(\Sigma_h-\delta M_h^2)/(q^2-M_h^2)\). For Z exchange the
corresponding transverse term has the same form while the longitudinal
part has relative correction \((\Sigma_L-\delta M_Z^2)/M_Z^2\).
Both projections are evaluated before contraction. The Z and Higgs
two-point functions supply the real pole shifts and the derivatives
for the external residues. The cubic Higgs variation includes its
tadpole contribution. In the \(ZZhh\) contact term the parameter
variation is \(\delta M_Z^2/M_Z^2-2\delta v/v\).
A spacelike massless bubble uses \(2+\log(\mu^2/|q^2|)\).

The maximum uncancelled UV coefficient and the effect of reversing
the loop origin were below \(3.26\,10^{-14}\) and \(4.02\,10^{-14}\)
on the 270-spin grid, measured against the norm of the tree spin
amplitudes at each kinematic point.

## Replay

Run from the repository root with Python 3, NumPy, SymPy, mpmath,
gfortran, CMake and MadGraph's copy of COLLIER.

~~~sh
r=tests/checks/neutral-elastic-reference
w=tests/results/neutral-elastic-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../gluon-boson-reference/box.f90" \
  "$r/../neutrino-boson-reference/moments.f90" "$r/../neutral-charged-reference/ir.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/box.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-reference/tensor.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/triangle.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/elastic.py" "$w" "$w"
for file in reference circular averaged; do
  cmp "$r/$file.csv" "$w/$file.csv"
done
~~~

The byte comparison assumes matching local compiler and library versions.
