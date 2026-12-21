# Electroweak four-fermion scattering at one loop

Start from the repository root. The example prints 17 virtual interferences
and five fully inclusive cross sections at 200 GeV. It reads SM model 1.
MadGraph is only needed to regenerate the independent references.

```sh
b=tests/results/ew-four
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" -j2 --target hepcat-sm-loop hepcat-loop-formulas \
  test_sm_four_fermion test_sm_four_integral test_sm_neutral_exchange
"$b/hepcat-sm-loop" models four
ctest --test-dir "$b" -R '^sm_(four_(integral|fermion|example|export)|neutral_exchange)$' --output-on-failure
```

## From spinors to a cross section

Include `model.hpp` and `sm_four_fermion.hpp` and link `hepcat_sm_loop`.
For example, annihilate an electron neutrino and antineutrino into a muon pair.

```cpp
using namespace hepcat;
using namespace hepcat::sm_loop;
model sm("models",1,"SM",4);
auto f = sew_four_fermion(sm,"ne","m");
auto tree = f.channels[0].tree_amplitude().latex();
auto loop = f.channels[0].loop_amplitude().mathematica();

ew_inputs in;
in.masses.fill(0);
in.masses[0] = 173;
in.mw = 80.419L;
auto x = evaluate_four_fermion(f,sm,40000,-14000,in);
auto ll = x.helicity({-1,1,-1,1});
auto rate = integrate_four_fermion(f,sm,40000,in,48);
auto pb = rate.inclusive * 389379338.L;
```

The example gives 3.60671 pb. Energy and mass inputs use GeV.
The last argument of the integral is the Gauss-Legendre order in the polar
angle. There are no angular cuts. The real correction is fully inclusive.
Use `rate.virt` and `rate.real` to check cancellation of the two infrared
poles and to read the separate finite contributions.

For charged exchange, write e.g. `sew_four_fermion(sm,{"ne","e","u","d"})`
for an incident electron neutrino and positron producing an up and an
antidown quark. Supply the names of the fermion fields in the order
$f,q,Q,g$ for $f+\bar q\to Q+\bar g$. The first line is leptonic.
All external masses and the mass inside that line must vanish. A virtual
top on the second line retains its mass. The tests use diagonal flavor
mixing, zero widths and electroweak corrections only.

For annihilation, supply the physical Mandelstam $s,t$. For scattering
$f+g\to q+Q$ supply the signed transfers $(p_f-p_q)^2,(p_f-p_Q)^2$
and pass `true` to `helicity` after the helicity array. Entries are
twice the physical helicities, in beam order followed by final order.
The numerical result sums colors and spins before averaging. Divide by
two per incident charged lepton and by one per incident neutrino.
The virtual columns are the coefficients of twice the real part of the
Born amplitude conjugated times the loop amplitude. These can still
contain infrared poles after the ultraviolet poles cancel.

## Inspect the expression

```sh
f="$b/hepcat-loop-formulas"
"$f" models sm four.ne.ne.m.m.LL.tree latex
"$f" models sm four.e.e.b.b.LL.loop mathematica
"$f" models sm four.ne.e.u.d.LL.boxes plain
"$f" models sm four.ne.ne.u.u.rate.real latex
```

Choose `LL`, `LR`, `RL`, `RR`, `XLR` or `XRL`. Equal-chirality exchanged
terms already contribute to the corresponding direct coefficient.
The last two labels distinguish the remaining exchanged helicities.
The `tree` and `loop` expressions include the external `spinor`.
The `vertices`, `exchange` and `boxes` coefficients give the two ends,
the renormalized two-point insertion and the loops joining the two lines.
The labels `double`, `single` and `photon` isolate the diagonal photon
correction to the ends. Other integrals can carry additional poles.
The symbolic output retains the regulated masters, renormalized
two-point functions and counterterms. See the [exchanged currents](SM-neutral-exchange.md)
and [scalar and tensor integrals](SM-four-integral.md).
The mixed chiral box uses `LoopMixedD[s,t,u,v,b]`. Triangle insertions use
the metric coefficient `LoopC00[0,s,0,u,v,b]` directly. The integral
definitions and endpoint limits are given in that reference.

The `rate` selectors `born`, `double`, `single` and `real` return the
integrated Born term and the poles and finite term of final radiation.
They require neutral incident leptons and a distinct final pair with only
neutral annihilation at tree level. Charged beams require initial radiation.
Identical particles or a second pairing also change the integral.

The [MadLoop reference](../../tests/checks/ew-four-madloop/README.md) checks
individual helicities and spin averages. The [rate comparison](../../tests/checks/ew-four-madloop/rates.md)
combines a separate MadLoop integration with the published integrated photon
term. It tests this inclusive observable without an event generator.
