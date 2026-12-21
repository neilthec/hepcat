# Three external gluons and a neutral particle

For model 1 gluon fusion with one gluon in the final state use
gA for a photon, gZ for a Z, or gh for a Higgs. The outgoing
gluon sets the scattering angle. All quark masses are retained.
Use zero widths. Keep the two incoming gluons in external order.

~~~
build=tests/results/build
dir=tests/results/three-adjoints
"$build/hepcat-loop-formulas" models sm gluoncurrent.gZ.xxty.f mathematica
"$build/hepcat-sm-loop" models gluon-current --spinas "$dir"
cmake -S "$dir" -B "$dir/build" -DHEPCAT_BUILD="$PWD/$build" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$dir/build"
"$dir/build/pair-run" models gh 300 0.3
ctest --test-dir "$build" -R sm_gluon_current --output-on-failure
~~~

The [polarization labels and build instructions](SM-gluon-fusion.md)
are shared with the two-adjoint calculation. Use latex to print a
LaTeX formula. Choose d or f for the coefficients in

$$
 \mathcal M^{abc}=d^{abc}D+f^{abc}F.
$$

These are signed complex coefficients with all phases included.
A column encountering the generators in order a,b,c gives
$\mathrm{tr}(T^cT^bT^a)=(d^{abc}-i f^{abc})/4$.
Reversing the order changes only the color-odd sign. Three vector
emissions with a scalar end give only F. A fourth vector coupling
gives D. Both occur for Z production through the two different
chiral combinations. Sum all doublets before testing the axial
Ward identity.

The two contributions to F can be inspected with box and joined.
For the latter the gluons i and j supply a transverse spinor matrix

$$
 \frac{(X_i\cdot X_j)(p_i-p_j)+2(X_i\cdot p_j)X_j-2(X_j\cdot p_i)X_i}
      {(p_i+p_j)^2}.
$$

Here p and X are two-component momentum and polarization matrices,
and the dot is the bilinear determinant product. Attach this matrix,
the remaining gluon and the neutral particle to a three-link cycle.
Sum the three cyclic choices of i,j. The Ward check must act on
their sum with the four-link term.

Evaluate a small set of points together to share symbolic construction.
For every spin the SPINAS state contains both coefficients. Its amp
returns the color projection and color_sum returns
$(40/3)|D|^2+24|F|^2$. The averaged result includes a factor of 1/256.
The regression also sums explicitly over all 512 color triples.
It tests the [signed amplitudes](../../tests/checks/gluon-current-reference)
and both [MadLoop color coefficients](../../tests/checks/gluon-current-madloop).
For gh the validation UFO uses the opposite overall vertex phase.
The unconverted numbers are preserved.
