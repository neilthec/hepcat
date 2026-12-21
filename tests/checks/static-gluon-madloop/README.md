# Spacelike chromomagnetic checks with MadLoop

[chromatic.py](chromatic.py) isolates the QED-like part of the QCD
quark vertex and, separately, the complete electroweak correction to
the same color-octet vertex. For each of the six quarks, normalize
the Pauli term to $g_s T^a$. We use [model 1](../../../models/vars1.mdl)
masses and couplings, diagonal mixing, $\mu=M_Z$ and zero widths.
The top has a charged-current cut. Its imaginary part is retained.

The probe is elastic backward scattering of the target quark and
a distinct down-type spectator. We permute complete mass and Yukawa
doublets into the top or bottom slot, taking the lighter remaining
down-type quark as spectator to control the boost. The color-octet
Born channel is the only tree in each export. The loop filter
selects the gluon attachment and the two external target legs. With
a virtual electroweak correction it accepts the complete set of
10 triangles and four rational terms in Feynman gauge, including the
charged and neutral unphysical scalars. In QCD it accepts exactly
one triangle with one internal gluon, plus one rational term.
The color factor on the target is $C_F-C_A/2=-1/6$. The two-gluon
topology has an infrared singularity in the static limit and is
excluded from this test. We make no claim of a finite total static
QCD moment.

The [electric and magnetic projections](../static-madloop/)
cancel tree-proportional shifts and project out the Pauli form factor.
The private model copy retains local rational terms and omits the
stock UV shifts. In the generation used here the private copy was
named Portal, equivalent to FullDecays in the driver. The target and
spectator masses, all partners and CKM values are assigned in the
same way for the electroweak and QCD runs. We check the QCD result
at each spacelike transfer $\tau=-q^2/(4m^2)$ against

$$
 -\frac{g_s^2}{48\pi^2}
   \frac{\operatorname{asinh}\sqrt\tau}{\sqrt{\tau(1+\tau)}}.
$$

## What was verified

[moments.csv](moments.csv) lists the two complex results at zero
transfer, using a degree-six extrapolation at seven successive
halvings of $\tau$. We start at $0.04$ except for the top
electroweak case, where the lower partner mass requires $2\times10^{-5}$.
The spread is the difference in magnitude between the two overlapping
degree-five estimates, computed as the modulus of their complex
difference. The extrapolation uses no HEPCAT result.

In [transfers.csv](transfers.csv) the primary columns use MadLoop
numerators with the independent [binary128 COLLIER bridge](../static-madloop/tensor.f90).
It reconstructs each quadratic numerator, tests an extra momentum and
uses the known on-shell external invariants for soft triangles.
The native columns use the same generated project with its original
CutTools reduction. All 5,376 fixed-spin calls reported status 120
with zero instability warnings. Nevertheless, for the two lightest
quarks the native electroweak scalar reduction gives residual projected
poles up to $6.17\times10^{-8}$ and differs from the tensor reduction
in the finite part by up to $9.95\times10^{-3}$. We keep these raw
numbers for diagnosis and use the tensor bridge uniformly for all
flavors. The difference of the resulting static moments from the
[direct reference](../static-gluon-reference/reference.csv) is below
$6.20\times10^{-14}$ for the total electroweak correction and
$3.78\times10^{-13}$ for the one-gluon term. The comparison does
not resolve every small weak contribution separately.

## Reproduction

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md)
and an existing binary128 COLLIER build or the build below. Set
MG5 and UFO to absolute paths. From the repository root

~~~sh
root="$PWD"
bash csource/qed_nlo/build-collier-quad.sh "$MG5" "$root/tests/results/static-quad"
col="$root/tests/results/static-quad/COLLIER-1.2.9"
work=$(mktemp -d "$root/tests/results/static-gluon.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/static-gluon-madloop/chromatic.py" "$MG5" "$UFO" "$col"
~~~

Use `--reuse` for the linked projects or `--replay` for the 48 logs.
The archive at
`tests/results/static-gluon-mg/static-gluon-madloop-raw.zip`
is local. A fresh run needs no earlier files.
