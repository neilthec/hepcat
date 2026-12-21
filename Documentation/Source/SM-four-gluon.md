# Four-gluon scattering with massive quarks

Use `hepcat::sm_loop::sew_four_gluons(sm,"xxtt")` from
`sm_four_gluon.hpp` for the three color coefficients of the Born and
virtual amplitudes. With the model read from directory `models`, all
six quarks have their model-1 masses. The external gluons are massless.
The coupling uses six active flavors in the modified minimal subtraction
scheme. A model with a massless quark would need an additional collinear
term and is rejected by this interface.

## Use a fixed spin and color order

The two incoming transverse axes are x and y. The axes of the scattered
particles are t in the scattering plane and y normal to it. Define
\(D_{ijkl}=\mathrm{tr}(T_i T_j T_k T_l)+\mathrm{tr}(T_l T_k T_j T_i)\)
with \(\mathrm{tr}(T_i T_j)=\delta_{ij}/2\).
The array order is 1234, 1324, 1243. For three colors the sum of the
three double traces equals the sum of these three tensors. Consequently
the adjoint part of coefficient i is three times its ordered primitive
plus twice the sum of all three primitives. The overlap matrix has
diagonal entries 23/3 and off-diagonal entries -4/3. Interference
retains these overlaps.

For example, with `$b` set to the HEPCAT build directory

~~~sh
"$b/hepcat-loop-formulas" models sm fourgluon.xxtt.1234.loop latex
"$b/hepcat-loop-formulas" models sm fourgluon.xxtt.1234.loop mathematica
~~~

The final selector can be `born`, `adjoint`, `quarks`, `local` or `loop`.
The massless bubble at zero transfer represents
a UV pole minus an IR pole. Preserve both separately. The spin sum in
the closed product has dimension D-2. Its terms of order epsilon multiply
both single and double poles. The integral evaluator retains the finite
contributions through second order in epsilon.

## Use the generated SPINAS class

Enable `HEPCAT_SM_PAIR` with COLLIER for the numerical client.

~~~sh
d=tests/results/four-gluon
"$b/hepcat-sm-loop" models four-gluon --spinas "$d"
cmake -S "$d" -B "$d/build" -DHEPCAT_BUILD="$PWD/$b" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$d/build" --parallel 2
"$d/build/pair-run" models 500 -0.4
ctest --test-dir "$b" -R '^sm_four_gluon(_formula|_spinas)?$' --output-on-failure
~~~

The project writes 96 formulas in each format. The generated class
`four_gluon_project::process p(sm,500,-0.4)` evaluates all linear
coefficients using the HEPCAT loop library. Here 500 is the
center-of-mass energy in GeV and -0.4 is the scattering cosine.
Use `p.amp({2,2,-2,-2})` for the physical doubled helicities.
The returned fields are `born`, `ir2`, `ir` and `loop`. The finite part
uses the same normalization of the dimensional factor as in the
[comparison](../../tests/checks/four-gluon-reference/). With
`p.summed(h)` the colors are summed at fixed helicities. With
`p.average()` the final spins are also summed and the result divided by
256 for the incident spins and colors. Both return the Born square and
the complex interference with the two poles and the finite coefficient.

Ten of the sixteen helicity choices have vanishing tree amplitudes.
Use `p.finite_square(h)` to sum the squared finite amplitude over
colors for such a choice. The leading loop square can be checked even
where the interference vanishes. For a general spin state this function
gives only the square of the finite coefficient. No flux, identical
particle weight, real radiation or integration is included.

The [signed check](../../tests/checks/four-gluon-reference/) uses six
sets of external colors and both linear and circular polarizations.
The [MadLoop check](../../tests/checks/gluon-elastic-madloop/) compares
the color sums and the initial averages. Each reference is generated
independently of HEPCAT.

For the 30 leading squares, the largest relative difference with the
unmodified rational vertices of the reference UFO was 1.214e-5. Its
quark contribution to the two-gluon rational term included mass terms
only for bottom and top. Using the same mass dependence for all six
quarks in the scratch reference gives a maximum below 3e-13. Both
sets of [unrounded results](../../tests/checks/gluon-elastic-madloop/zero-controls.csv)
are retained. This change is confined to the validation calculation.
