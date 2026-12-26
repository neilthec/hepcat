# Sewing from elementary amplitudes in C++

Read the elementary interactions once. In the SM they consist of 71 cubic
entries and the four-Higgs coupling. No four-point table is needed to run
this example from the repository root.

```cpp
#include "hepcat.hpp"
#include <iostream>

int main() {
    hepcat::model sm("models", 1, "SM");
    hepcat::amplitude zz({"h", "h", "Z", "Z"}, sm);
    zz.construct();
    std::cout << zz.final_amplitude().plain_text() << '\n';
    return zz.last_construction().validation.passed() ? 0 : 1;
}
```

With physical poles and no supplied trial terms, the automatic constructor
uses direct sewing for supported elementary inputs. The preparation is
shared across copies of the model. To inspect it explicitly, call
`hepcat::make_sewing_model(sm)`. Its `inputs` field lists the independent
quartic vertices. In QED, model 3 contains the two photon helicity entries
and needs no quartic vertex.

## Checking residues with freshly sewn factors

Save the amplitude to be tested first. Start the check with the cubic rows
alone, for example `hepcat::model lower("models", 1, "SM", 3);`. For each
missing factor, sew the complete lower amplitude in the order given by
`legs` and use `lower = lower.with_factorization_amplitude(legs, factor);`.
The returned table keeps the original labels and checks the external masses.
It rejects duplicate particle lists, including permutations. A zero factor
can be supplied explicitly.

The order matters even when two legs have identical names. Interchanging
two identical neutrinos reverses the sign of the amplitude. The channel
builder accounts for the permutation when it joins the two factors.
The [nine-point check](../../tests/SM-9-point/check-residues.cpp) uses
these tables only after construction and leaves the model files untouched.

## What determines the local term?

Take two real scalar couplings to the same massive conjugate vector pair.
Write each cubic as $f_a\langle12\rangle[12]$, where the two spin indices
on a vector are symmetrized. In the spin sum, assign a mass factor to either
vector with equal weight. Each summand makes this choice only once.

For two scalar attachments and external vectors 3 and 4, two contractions of
the on-shell spinors give numerators whose difference is
$(P^2-M^2)\langle34\rangle[34]$. The residues therefore agree. Keeping half
this difference cancels one propagator. Summed over both attachment orders,
the additional term in the diagonal contraction convention is
$-f_a f_b\langle34\rangle[34]/2$. Relative to the crossed convention it is
$+f_a f_b\langle34\rangle[34]/2$. Both descriptions give the same amplitude.

The implementation collects the local product before joining further legs.
This uses both cubic interactions once. On a chain of three such cubics the
middle one cannot supply its mass factor on two different internal lines
at once. Replacing each propagator independently would give a spurious
five-point interaction.

Minimal vector self-couplings use the antisymmetric difference between
spinor pairings on a shared line. The cubic coefficients, mass factors,
conjugate helicities and color fix its weight. The resulting SM library of
nine local structures includes the single independent four-Higgs coupling.
No target amplitude or high-energy fit enters this construction.

## Validation and scope

A residue at four points needs only two cubics. To check higher-point cuts,
give the complete lower amplitudes separately. For example,

```cpp
hepcat::model lower("models", 2, "SM", 5);
hepcat::amplitude six({"Z","Z","h","h","h","h"}, sm, lower);
six.construct();
```

The validation report lists missing inputs in `skipped_residues`. Inspect
`passed()` for complete coverage or `passed_available()` for just the checks
that ran. A local scalar coupling cannot replace a complete lower amplitude.
High-energy behavior and independent signed comparisons test the result.
To exercise the older factorization and completion method, pass
`construct_options` with `method = hepcat::reconstruction_method::diagrams`.

The rules use tensor structure, particle conjugation and model parameters.
They cover the supported matter currents, minimal massive vector pairs
coupled to real scalars, conjugate charged vectors coupled to neutral
vectors, and the minimal massless adjoint pair with HEPCAT's color algebra.
A theory with independent quartics, derivative scalar currents, additional
gauge tensors or a more general Lie algebra can require more input.
The single-model preparation rejects unsupported vector structures. Use
explicit lower-amplitude inputs and the appropriate construction method for
an extended theory. No inference about an unlisted independent coupling can
be made from pole residues alone.
