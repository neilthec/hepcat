# Independent gluon-initiated quark-pair references

[partons.py](partons.py) is a one-loop Feynman calculation with the
two-component open fermion lines, closed traces, adjoint vector rules
and tensor moments of the [charged-current](../charged-current-boson-reference/)
and [four-gluon](../four-gluon-reference/) checks. All model-1 masses
are kept, with diagonal mixing, real on-shell electroweak shifts,
zero widths, Thomson charge and six active quarks in the
\(\overline{\rm MS}\) definition of \(g_s\). It reads no HEPCAT or
MadLoop amplitude data.

## Reactions, spin and color

The neutral reactions have the gluon first, followed by \(A,Z,h\)
or another gluon, and final \(q\bar q\) for each of six flavors.
For \(W^+G\) the up-type quark is first, with its partner
antiquark second. For \(W^-G\) the up-type antiquark is first.
The first incoming direction is \(+z\). The angle to the first
outgoing particle has cosine \(0.3,-0.4,0.27\) at
\(\sqrt{s}=300,500,800\) GeV respectively, with 400 GeV replacing
300 GeV for \(t\bar t\). We take \(\mu=M_Z\). The spin basis and
negative-charge phase are as in the [W current check](../charged-current-boson-reference/).

The [linear](reference.csv) and [circular](circular.csv) tables give
the tree, IR double and single poles, and the finite term in two
conventions. Each color coefficient is complex. The single-gluon
color tensor is \(T^a_{ij}\), with \(i\) the quark and \(j\) the
antiquark even for a negative W. For \(GG\), the entries in columns
labeled by color 1, 2, 3 multiply
\[
 (T^a T^b)_{ij},\qquad (T^b T^a)_{ij},\qquad
 \delta^{ab}\delta_{ij}.
\]
The tree is repeated in the EW and QCD rows. For EW we retain the
virtual photon. The QCD part includes closed quark currents where
the two gluons connect to the other gauge or Higgs field.

The [averages](averaged.csv) use the full complex interference
\(2 B^\dagger {\cal C} V\) and tree square \(B^\dagger {\cal C} B\),
summing final spins and dividing by the incident spin and color
counts. For one gluon \({\cal C}=4\). For two,
\[
 {\cal C}=\begin{pmatrix}
 16/3&-2/3&4\\ -2/3&16/3&4\\4&4&24
 \end{pmatrix}.
\]
The coefficients named `raw_re,raw_im` use the native COLLIER
finite convention. The `re,im` columns use MadLoop's convention,
adding \(\pi^2/6\) times the double pole as verified by the
[spacelike triangle test](../four-gluon-reference/). These are
virtual terms before real radiation and subtraction.

## Independent summation

The open line carries a momentum matrix or its adjugate between
like chiralities and the fermion mass at a flip. We attach both
observed fields in all possible orders on the internal fermion
and the boson returning to its two endpoints. A boson attachment
can carry two external fields. A gluon on a virtual gluon has
both an orbital term and a spin term. At the contact vertex we
multiply them by the anticommutator and commutator of the adjoint
generators respectively. For each assignment the explicit matrices
are contracted before projection onto the three tensors above.
On a single incident gluon the three possible color factors are
\(C_F,C_F-C_A/2,C_A/2\). We also evaluate both corrected ends
and the two-point insertion on each exchanged fermion.

For the two-gluon beam the three-gluon vertex enters along with
its two corrected ends and the gluon self-energy. We compute
the \(GG A,GG Z,GG h\) closed quark triangles with both arrow
directions, keeping the two weak chiralities separate. In the
one-gluon reactions these currents supply an off-shell gluon
coupling to the final quark line. The complete calculation includes
the field residues and coupling shifts. With
\(a=g_s^2/(16\pi^2)\) the net external gluon shift per incident
gluon equals
\[
 a\left[-\frac{\beta_g}2\Delta_{\rm IR}
       -\frac{2 T_R}{3}\sum_q \log\frac{\mu^2}{m_q^2}\right],
 \qquad \beta_g=11 C_A/3.
\]
This combines a scaleless massless on-shell bubble, the massive
quark terms and the six-flavor coupling shift.

## Checks

We test the soft photon coefficient as in the W current check.
For \(n\) gluons the QCD double pole must equal \(-a n C_A B\).
Define \(r=p_3\cdot p_4/(m_3m_4)\) with positive physical
energies and \(X=(\operatorname{acosh}r-i\pi)/\sqrt{1-r^{-2}}\).
The single pole is checked separately as
\[
 a\left[-2 C_F-\tfrac n2\beta_g
 -2{\bf T}_3\cdot{\bf T}_4 X
 +2\sum_{i\in G,\,j=3,4}{\bf T}_i\cdot{\bf T}_j
       \log\frac{\mu m_j}{2p_i\cdot p_j}
 +2\sum_{i<j\in G}{\bf T}_i\cdot{\bf T}_j
       \log\frac{\mu^2}{-2p_i\cdot p_j-i0}\right] B .
\]
Each external color operator is applied before the color projection.

For an outgoing top we keep the primary real shifts as well as
the [linear](physical-top.csv) and
[circular](physical-top-circular.csv) external top residue
transfer and the [separate complex top calculation](complex-top.csv).
The phase and mass shifts come from the [two-point
comparison](../neutral-charged-reference/). The [momentum
replacements](ward.csv) show the effect of restoring the absorptive
part of the top shifts without altering the real spin interference.
The generator checks both loop origins, the UV and soft poles,
spin labels, momentum replacements, color closure and the CP
relation between the charged reactions.

The comparison includes 4,320 spin, color and coupling components
in each basis. In units of the tree spin norm the largest UV, IR
single and double pole residuals were below \(8.60\,10^{-15}\),
\(1.14\,10^{-15}\) and \(4.94\,10^{-17}\), respectively. With the
top diagnostic the momentum replacement residual was below
\(1.02\,10^{-13}\). Changing the loop origin shifted the amplitudes
by at most \(1.04\,10^{-12}\) in those units. The CP comparison gave
an absolute residual below \(2.76\,10^{-14}\).

## Replay

Run from the repository root with Python 3, NumPy, mpmath, SymPy,
gfortran, CMake and MadGraph's copy of COLLIER.

~~~sh
r=tests/checks/gluon-quark-reference
w=tests/results/gluon-quark-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../gluon-boson-reference/box.f90" \
  "$r/../neutrino-boson-reference/moments.f90" "$r/../neutral-charged-reference/ir.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/box.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-reference/tensor.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/triangle.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../gluon-boson-reference/box.f90" "$r/../four-gluon-reference/moments.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/moments.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/partons.py" "$w" "$w"
for file in reference circular averaged physical-top physical-top-circular complex-top ward; do
  cmp "$r/$file.csv" "$w/$file.csv"
done
~~~

A byte comparison assumes matching local compiler and library versions.
