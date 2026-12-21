# Loop-induced neutral electroweak scattering

[neutral_bosons.py](neutral_bosons.py) is an independent Feynman
calculation of the twelve neutral four-boson families with a vanishing
tree amplitude. It uses two-component spinors and the model-1 masses
and couplings with zero widths. The loop integrals use COLLIER.
The calculation has no HEPCAT or MadLoop amplitude input.

## Conventions

The process string gives the two incident and then the two outgoing
particles. The first incident momentum is along \(+z\), the first
outgoing momentum along \(n=(\sin\theta,0,\cos\theta)\).
The three points are \((\sqrt s,\cos\theta)=(300,0.3),(500,-0.4)\)
and \((800,0.27)\) in GeV, with \(\mu=M_Z\).

[reference.csv](reference.csv) gives the 630 signed complex projections
in the [linear basis](../gluon-boson-reference/). The incident
transverse polarizations are \(x,y\), and the final pair uses
\(t=(\cos\theta,0,-\sin\theta)\) and \(y\). Each longitudinal
state has components \((|\mathbf p|,E\hat{\mathbf p})/M_Z\).
The h label is a scalar. The first two result columns are the total.
The next four give the fermion and charged boson contributions to the
proper four-point vertex. The last four give the fermion and boson
three-point corrections contracted with a tree vertex. Only the
sum is compared across gauges. [circular.csv](circular.csv) uses
twice the physical helicities with the same transverse phases as the
linear-to-circular conversion for gluon fusion. The square column is
per spin. For an average sum all squares then divide by the number of
physical incident spin states. No identical-particle factor is included.

## Loops

Each closed fermion line is the trace of ordered two-component spinor
matrices or their adjugates with all mass insertions. We sum all nine
charged species with their color multiplicities. A neutral triangle
with three Z vertices also receives all three neutrinos, included with
zero mass and a purely left-handed coupling. In particular the
mass-independent odd local terms cancel over complete generations.
The [rank-four trace terms](../gluon-boson-reference/) are included
before summing both arrow orientations. For the photon, neutral vector
and scalar triangle the rank-two local term per orientation is
\(m^2(g_{1L}+g_{1R})(g_{2L}+g_{2R})e_1\cdot e_2/(2v)\), before
the common loop sign and weight.

For the independent bosonic check we use the background-field rules of
[Denner, Dittmaier and Weiglein, Appendix A](https://arxiv.org/pdf/hep-ph/9410338#page=27)
at quantum gauge parameter one. In our field conventions the W charges
are \(e,e c_W/s_W\), and the charged scalar charges are
\(e,e(c_W^2-s_W^2)/(2s_W c_W)\) for a photon and a Z respectively.
The virtual W, charged scalar and charged ghosts all have mass \(M_W\).

With incoming field momentum \(p\), polarization \(a\), charged line
momentum \(k\) and charge \(Q\), the W insertion is
\[
 Q[(2k+p)\cdot a\,{\bf 1}+2(p\otimes a-a\otimes p)] .
\]
The scalar and ghost use only the first term with their own charges.
The two-vector insertion is \(-2Q_iQ_j\,a_i\cdot a_j\) on each
diagonal. The W and ghost h insertions are \(2M_W^2/v\), and the
charged scalar has \((2M_W^2+m_h^2)/v\). Divide each by \(v\) for
two h fields. Between the charged scalar and W we include the h
derivative term \(-2M_W p/v\) and the Z mixing term
\(\pm2M_WM_Z a/v\), with opposite signs on the two orientations.
The Zh contact is the latter divided by \(v\). The ghost trace has
weight \(-2\). The extra \(D-4\) vector polarizations multiply the
UV pole of the orbital term and contribute its finite shift.

The cyclic partitions of four fields give six boxes, twelve triangles
with one two-field vertex and three bubbles. A three-field loop has
two triangles and three bubbles. The program evaluates these sets as
matrix polynomials, retaining only the nonzero matrix entries for
the allowed couplings. It uses exact mass squares for the external
invariants. The equal-mass bubble has odd first moment \(-p B_0/2\).

## Reducible contributions and controls

The only neutral tree junctions needed are hhh and hZZ. For grouped
incoming legs \((i,j)\) let \(p=p_i+p_j\). The scalar source equals
\(3m_h^2/[v(p^2-m_h^2)]\) for hh, and
\(-2M_Z^2 a_i\cdot a_j/[v(p^2-m_h^2)]\) for ZZ. A Zh pair supplies
\[
 \frac{2M_Z^2}{v(p^2-M_Z^2)}
 \left(a_Z-\frac{p\cdot a_Z}{M_Z^2}p\right).
\]
This uses the freedom to choose the unitary background gauge for the
tree exchange. Background electromagnetic invariance removes the
photon to Z transition on a real photon. There is no independent
neutral counterterm in these loop-induced combinations. Odd numbers
of neutral vectors have no net charged boson loop. The fermion
contribution to AAAh and Ahhh cancels as well. The tables preserve
the residuals of the numerical sums.

We check the UV pole and the Ward contraction of every real photon
separately for each loop sector. A second calculation cyclically
moves the origin of each loop. The largest residuals, normalized to
the largest ordered term, are \(4.14\times10^{-15}\) for UV,
\(3.14\times10^{-14}\) for the photon Ward identities,
\(6.19\times10^{-14}\) for reversal and \(8.90\times10^{-14}\) for
rerouting.

## Replay

Run from the repository root with Python 3, NumPy, mpmath, SymPy,
gfortran and CMake, choosing a new binary128 build directory.

~~~sh
r=tests/checks/neutral-boson-reference
w=tests/results/neutral-boson-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../gluon-boson-reference/box.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/box.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-reference/tensor.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/triangle.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/neutral_bosons.py" "$w" "$w"
cmp "$r/reference.csv" "$w/reference.csv"
cmp "$r/circular.csv" "$w/circular.csv"
~~~

The final comparisons test exact replay on the same machine. Roundoff
can differ between platforms.
