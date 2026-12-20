# Electroweak production of a massive fermion pair

For model 1 with the electron and top masses from the files, use
[charged-pair radiation](SM-pair-photon.md), the
[photonic loop and rate](SM-pair-virtual.md) and the
[SPINAS export](SM-pair-spinas.md). The virtual examples below take
a separate massless incident limit.

Start with SM model 1 and the names of the incident and outgoing fermions.
Their antiparticles follow automatically. For example, `"ne","t"` gives
an electron neutrino and antineutrino producing a top pair.
HEPCAT keeps the two external spinor lines and sews all the allowed
electroweak products between them. This example assumes massless
incident leptons, a massless weak partner on that line, a distinct final
pair, diagonal quark mixing, zero widths and only neutral exchange at
tree level. Top quarks are external states. The calculation omits their
decays and all QCD corrections.

## Symbolic helicity amplitudes

Run from the repository root. Symbolic calculation works in the ordinary
C++ build without a numerical integral library.

```sh
b=tests/results/ew-pair
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" -j2 --target hepcat-loop-formulas
f="$b/hepcat-loop-formulas"
"$f" models sm pair.ne.t.-+-+.tree latex
"$f" models sm pair.ne.t.-++-.boxes plain > "$b/connecting.txt"
"$f" models sm pair.e.t.-+-+.loop mathematica > "$b/pair.wl"
```

The signs refer to the incident fermion, incident antifermion, final
fermion and final antifermion in that order. The azimuth of the outgoing
fermion is zero. HEPCAT constructs the external spinors using
`LoopS` and `LoopCosTheta`, the energy squared and the polar cosine
relative to the incoming fermion. Choose `tree`, `vertices`, `exchange`,
`boxes` or `loop`. The three one-loop contributions are
the two ends including their counterterms, the renormalized two-point
insertions, and the cycles joining the lines twice. The full `loop`
expression includes all three. It retains the regulated integrals and
counterterms. Its size can exceed a megabyte for a single spin assignment.

`LoopPairB`, `LoopPairC` and `LoopPairD` carry two coefficient indices
followed by the [cyclic invariants and squared masses](SM-pair-integrals.md).
The indices (0,0) select the scalar integral, (i,0) a linear coefficient,
(i,j) the coefficient of two nonzero shifts and (-1,-1) the metric.
Indices start at one for the first nonzero shift. Symmetric terms are
already combined. For four links the shifts are $-p,-L,P$ in the direct
product, where $p$ is the incident momentum, $L$ the total momentum and
$P$ minus the outgoing antifermion momentum. The crossed product uses
$-Q$ instead of $P$, with $Q$ the outgoing fermion momentum. Removing
the first fermion link drops $-p$. The two-vector term retains only $-L$.

## Numerical example

Use a Fortran compiler matching the [COLLIER installation](SM-pair-integrals.md).
The optional target supplies coefficient integrals only. MadGraph is
needed only to regenerate the [independent reference](../../tests/checks/ew-pair-madloop/README.md).

```sh
cmake -S csource -B "$b" -DHEPCAT_SM_PAIR=ON -DCOLLIER_ROOT="$COLLIER_ROOT"
cmake --build "$b" -j2 --target hepcat-sm-loop test_sm_massive_pair \
  test_sm_massive_exchange test_sm_pair_integrals test_sm_pair_spin
"$b/hepcat-sm-loop" models pairs --benchmark
ctest --test-dir "$b" -R '^sm_(massive_pair|massive_exchange|pair_.*)$' --output-on-failure
```

Include `model.hpp` and `sm_massive_pair.hpp`, then link `hepcat_sm_pair`.
The same symbolic formula can be reused at many energies and angles.

```cpp
using namespace hepcat;
using namespace hepcat::sm_loop;
model sm("models",1,"SM",4);
auto f = sew_massive_pair(sm,"ne","t");
auto expression = massive_pair_helicity(f,sm,{-1,1,-1,1});
auto text = expression.tree.latex();

ew_inputs in;
in.masses.fill(0);
in.masses[0] = 173;
in.mw = 80.419L;
auto x = evaluate_massive_pair(f,sm,250000,.3L,in);
auto one = x.helicity({-1,1,-1,1});
auto rate = integrate_massive_pair(f,sm,250000,in,64);
auto pb = rate.inclusive * 389379338.L;
```

At 500 GeV, `pb` is 0.64756875. The input uses the defaults
$M_Z=91.188$ GeV, $M_h=125$ GeV, $\mu=M_Z$ and $1/\alpha=132.507$.
For a bottom pair set `in.masses[1]=4.7L` and use
`massive_current_options opt; opt.charge_at_mz={"b"};` as the final
argument of both numerical calls to match the reference charge definition.
Use order 256 for the bottom angular integral at this energy.
The default charge subtraction for a massive field is at zero momentum.
An extra massive subtraction at the Z pole affects both ends.

`one.coefficient` contains complex Born, ultraviolet, single infrared
and finite amplitudes. `one.pole2` is the double infrared coefficient.
The scalar columns `born`, `double_pole`, `single_pole` and `finite`
are the color-summed Born square and the interference, including the
factor two. The corresponding columns of `x` sum all spins before the
initial average. Divide by four for unpolarized electron beams.
A physical neutrino beam has just one helicity. MadLoop's reference
tables average over both incident labels even for neutrinos.

## Real photons and the limits of the comparison

For neutral beams, `integrate_massive_pair` adds unrestricted final
radiation using the [massive current](SM-massive-exchange.md). The
subtraction boundary `opt.cutoff_fraction` moves terms between the soft
integral and the finite remainder. It imposes no photon cut.
For charged beams with the explicit massless benchmark inputs, include
`sm_charged_pair.hpp` and use `integrate_charged_pair(f,sm,s,in)`.
This combines radiation from both pairs, their interference and the
two incident collinear counterterms. The result is a partonic coefficient
in the MS-bar scheme. It requires beam distributions in the same scheme
to describe a collider. A nonzero electron mass must use the separate
[model-mass calculation](SM-pair-photon.md).

With the same inputs as the top example, set
`auto f=sew_massive_pair(sm,"e","t");`. At 500 GeV the massless-beam
coefficient including the Born term is 0.51153691 pb. The default
factorization scale is the center-of-mass energy. Set
`charged_pair_options::factorization_scale` in GeV to change it.
The returned `real` includes `counterterm` once. Individual pieces
and the soft-subtracted remainders remain available for
[comparison with MadGraph and MadLoop](../../tests/checks/ew-charged-pair-madloop/README.md).

For a resolved photon, use
`massive_pair_radiation(f,sm,s,in,x,y,z,phi)`. Here $x=2p_3\cdot k$,
$y=2p_4\cdot k$ with the photon along the positive third axis and
the outgoing fermion in the first and third coordinate plane at
positive first component. The incident neutrino has polar cosine
$z$ and azimuth $\phi$ in radians. Omit the last two arguments for
the average over incident directions. The tests compare 216 directional
values and the 36 averages to MadGraph. They compare the integrated
Born and virtual terms to MadLoop at common angular nodes.
The combined inclusive result is calculated in HEPCAT. The real
matrix element tests do not amount to an independent event-generator
integration of the inclusive cross section.
