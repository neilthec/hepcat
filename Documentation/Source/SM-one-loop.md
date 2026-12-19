# Higgs decay to two photons in native HEPCAT

This first Standard Model loop example integrates the top and W contributions.
It uses the elementary constructive model (model 1) and the two-component
spinor products. The starting point is the [tree sewing prescription](Cubic-sewing.md).
The charged fermion links are shared with the [QED loop calculation](QED-one-loop.md).
No complete amplitude table, reference model or external loop package is needed.

## Running the example

From the repository root with the [native build prerequisites](../../csource/README.md)
installed, run

```sh
b=tests/results/higgs
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" -j2 --target hepcat-sm-loop test_higgs_two_photons
"$b/hepcat-sm-loop" models
ctest --test-dir "$b" -R '^higgs_two_photons$' --output-on-failure
```

The [example program](../../tests/SM-1-loop.cpp) uses stable particles with
masses of 125, 173 and 80.4 GeV for the Higgs, top and W. To use the routines
in a C++ program, include `model.hpp`, `higgs_top.hpp` and `higgs_vector.hpp`
and link the CMake target `hepcat_sm_loop`.

```cpp
hepcat::model sm("models", 1, "SM");
const auto top = hepcat::sm_loop::higgs_top(sm, 125, 173, 64);
const auto w = hepcat::sm_loop::higgs_vector(sm, 125, 80.4L, 64);
const auto sum = top.weighted + w.weighted;
```

Both calls take the elementary model, Higgs mass, internal mass and
Gauss-Legendre order (default 48). Supply real positive masses in common
units. Increase the order to check convergence, especially near a threshold.
The routines support the minimal spinor structures and the ordered SM
species in model 1. They implement this decay only. They do not convert
arbitrary HEPCAT tree processes to loop amplitudes.

## Interpreting the result

The conventions are those of [Marciano, Zhang and Willenbrock](https://arxiv.org/abs/1109.5304).
For outgoing photon phases with the same sign of the two equal-helicity
amplitudes, multiply the sum by α [12]²/(4πv) or α ⟨12⟩²/(4πv). Here
v = 2 M_W sin(θ_W)/e. There is no opposite-helicity amplitude.
The width from these two contributions alone is
α² m_h³ |sum|²/(256 π³ v²). The lighter charged fermions are omitted.

| Contribution | Signed form factor at the example point |
| --- | ---: |
| Top, unit charge and color | −1.376261150027 |
| Top with color, electric charge and Yukawa normalization | −1.835014866703 |
| W | 8.323240710457 |
| Sum | 6.488225843754 |

The complex `form_factor` has the model weights stripped. Use `weighted`
to combine contributions coherently. The remaining helicity and Ward
projections have the same normalization as `form_factor`.
`uv_pole` tests the top spin trace. The W reduction requires exact
cancellation of the tadpole and logarithmic pole polynomials, throwing on
failure. `uv_residual` is the coefficient norm after this check.

## The W constant

The tree constructor derives the open two-photon product from the two
minimal W couplings. Keep that product once when joining unresolved
charged-vector emissions. With t = m_h²/(2 M_W²), the integrated trace
multiplies J0 by 16 and Jxy by −8(t + 3). These are the computed
`scalar_coefficient` and `moment_coefficient` fields. J0 and Jxy are
the integrals of 1 and xy over the unit triangle with the same denominator
1 − 2txy − i0. Canceling this denominator gives 2t Jxy = J0 − 1/2.
The coefficient of t in the second polynomial therefore determines
`large_s_limit`. No subtraction constant is supplied. The continuation of
the massive spin sums and the regulated integration are essential inputs.

## Checks

The [test](../../tests/checks/higgs-two-photons.cpp) evaluates signed
complex amplitudes on both sides of threshold, including the threshold
itself. It compares the calculation with the known analytic functions,
with the [unsubtracted dispersive integral](https://arxiv.org/abs/1601.00406),
and above threshold with the angular integral of two tree amplitudes.
The dispersive offsets are zero for the top and two for the W.
The test uses exported data from neither MadGraph nor CalcHEP.

For an additional comparison with CalcHEP 3.9.2 form factors, set CH to
the compiled CalcHEP directory. With GCC or Clang and GMP on the include
and library paths, use the static build above and run

```sh
c++ -std=c++17 -O2 -DHEPCAT_TEST_SLHAPLUS -Icsource \
    tests/checks/higgs-two-photons.cpp "$b/libhepcat_sm_loop.a" \
    "$b/libhepcat_reduce.a" "$CH/lib/libSLHAplus.a" "$CH/lib/ntools.a" \
    -lgmpxx -lgmp -pthread -o "$b/higgs-calchep"
"$b/higgs-calchep" models
```

The test accounts for the common sign convention of HggF and HggV.
It skips this external library at exact threshold because of its special
branch there. This is a comparison with another implementation of the
form factors. The two-tree cut is the independent calculation of the
absorptive part.
