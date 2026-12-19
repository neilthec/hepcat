# Integrating HEPCAT one-loop weights with CalcHEP and MadEvent

The two numerical programs provide the phase space, flux and integration.
HEPCAT supplies the squared amplitude. The two integrations test the
interfaces and their normalizations. An independent amplitude comparison
requires a separate calculation such as MadLoop.

Run the commands from the HEPCAT root. Set `CH` to the compiled CalcHEP
3.9.2 directory and `MG` to the root of MadGraph5_aMC 3.8.1. These versions
were tested. Each command takes a new output directory. The original
installations are left unchanged. Use just one host by specifying only
its corresponding option.

## Higgs decays

Build [the native Higgs example](SM-one-loop.md) first. The following
command integrates the partial widths for two photons, two gluons and
a Z and a photon, without cuts.

```sh
b=tests/results/higgs
python3 csource/sm_loop_hosts/run.py --hepcat "$b/hepcat-sm-loop" \
  --calchep "$CH" --madgraph "$MG" --output tests/results/higgs-widths
```

For example, append `--process gg --mh 400` to select only the gluon
channel at 400 GeV. A fermion with mass zero has zero Yukawa coupling.
The defaults use the comparison point with masses 125, 173, 4.7 and
1.777 GeV for the Higgs, top, bottom and tau. The other charged fermion
masses vanish. The W contributes to both channels with photons. Use
`--help` for the full parameter list. The defaults match the loop
comparison and differ from those of the standalone C++ example.

The input parameters are recorded in `inputs.json` and the partial widths
in `widths.tsv`. The columns give the full spin and color sum, the width
from the two-body phase-space formula, the result of each integration,
the reported integration error and the relative difference. The width
is in GeV. These are the leading nonzero loop-induced rates.

A spin-zero particle decaying to two on-shell particles has an angle-independent
spin sum. The exporter evaluates this sum once at the requested mass shell.
Change masses or couplings with the export command and a fresh output directory.
Editing a numerical host's parameter card alone cannot recompute the loop.
The workers check the external masses. MadEvent assigns half the spin sum to
each equal transverse helicity and handles the identical-particle factor.
For CalcHEP the callback includes that factor. Both count the two photons or
the two gluons only once.

At the default point the widths were 9.88255855 keV for two photons,
190.889396 keV for two gluons and 6.46683411 keV for a Z and a photon. The CalcHEP integrals agreed within
1.1 × 10⁻¹³ in relative terms. MadEvent gave an
offset of 1.706 × 10⁻⁸, consistent with its
`pi=3.1415926d0` in `genps.f`. Repeating the ZA survey in a temporary
copy using `3.141592653589793d0` gave a relative difference below
5 × 10⁻¹⁴. The default export leaves this
constant unchanged.

## Gluon fusion to two bosons

These processes require the shared tensor-integral provider. The following
build uses the binary128 version of COLLIER 1.2.9 in a new directory.

```sh
b="$PWD/tests/results/sm-scattering"
bash csource/qed_nlo/build-collier-quad.sh "$MG" "$b/quad"
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DHEPCAT_QED_NLO=ON \
  -DHEPCAT_COLLIER_QUAD=ON -DCOLLIER_ROOT="$b/quad/COLLIER-1.2.9"
cmake --build "$b" --target hepcat_sm_scattering -j2
provider="$b/libhepcat_sm_scattering.so"
if [ "$(uname)" = Darwin ]; then provider="$b/libhepcat_sm_scattering.dylib"; fi
d=tests/results/gg-aa-hosts
python3 csource/sm_loop_hosts/scatter.py --provider "$provider" \
  --calchep "$CH" --madgraph "$MG" --output "$d"
for channel in ggza ggzz ggww gghh; do
  python3 csource/sm_loop_hosts/scatter.py --provider "$provider" --process "$channel" \
    --calchep "$CH" --madgraph "$MG" --points 100 --iterations 3 \
    --output "tests/results/$channel-hosts"
done
```

Here each accepted momentum point calls the HEPCAT library. Both hosts
receive physical momenta ordered by incoming gluons then outgoing bosons.
The Z comes first for a Z and a photon. The positive W comes first for
a W pair. This calculation uses the identity quark mixing matrix. The HEPCAT provider sums the contributing quark amplitudes
coherently, including the scalar exchange when present, before squaring.
The provider averages over gluon colors and helicities. The callback divides
by two for identical particles. No parton distributions, running couplings
or parton shower are included.

| Option | Final particles | Partonic energy in GeV | Symmetry factor |
| --- | --- | ---: | ---: |
| `ggaa` | γ γ | 100 | 1/2 |
| `ggza` | Z γ | 250 | 1 |
| `ggzz` | Z Z | 250 | 1/2 |
| `ggww` | W⁺ W⁻ | 250 | 1 |
| `gghh` | h h | 400 | 1/2 |

The cut is `|cos(theta)| < 0.8` in the
partonic center of mass, where the angle is between the first gluon
and the first final particle. All external particles are on shell.
The defaults are MZ = 91.188 GeV, MW = 80.41900244575616 GeV
and mh = 125 GeV with zero widths. The six massive benchmark quarks
have masses of 173, 4.7, 3.5, 2.5, 1.5 and 1 GeV in
t, b, c, s, u, d order. The light masses here are test values chosen
to compare six massive flavors. For two photons,
`--mc 0 --ms 0 --mu 0 --md 0` includes four massless quarks. Both programs use alpha = 1/132.507 and alpha_s = 0.118
by default. The scattering provider determines the weak angle from
the W and Z masses. Regenerate the project to change masses, couplings or the cut.
For example, use `--roots 300 --cut 0.7` and a new output directory.

The cross sections and reported statistical errors are in pb in
`rates.tsv`. The short default survey is a check. Increase `--points`
and repeat with different `--seed` values for precision work. The counts
have different meanings. CalcHEP reports all production samples on the
frozen grid. MadEvent reports nonzero points and increases the proposal
count between iterations. The two hosts' statistical errors need not match.

The following check uses the generated settings for the default run.
It tests the CalcHEP numerical interface and the MadEvent callback
at specified angles and integrates the native provider independently
of both hosts with a 16- and a 32-node Gauss rule. For the other
channels change `d` to the appropriate output directory and replace
`ch-ggaa` by the matching name, for example `ch-ggww`, in the include path.

```sh
c++ -std=c++17 -O2 -I"$d/ch-ggaa" -Icsource/sm_loop_hosts/scattering \
  -Isource/internal/export -I"$CH/include" "-DHEPCAT_CALCHEP_ROOT=\"$CH\"" \
  tests/checks/sm-loop-hosts.cpp -L"$b" -Wl,-rpath,"$b" \
  -lhepcat_sm_scattering -o "$d/check"
"$d/check"
```

The MadEvent exporter generates one auxiliary phase-space channel.
It removes the auxiliary matrix-element calls before compiling the
survey worker. Run the supplied driver instead of launching the auxiliary
model or a separate helicity-recycling build. The scattering callback
supplies a spin and color sum for integration. It does not generate
polarized or color-selected events. CalcHEP uses the numerical interface
directly. The original HEPCAT model, provider and host installations
must remain accessible when rerunning the workers.

## Inclusive Z and W partial widths at NLO in QCD

For massless quarks, HEPCAT combines the virtual correction, integrated
subtraction terms and the finite real-emission remainder before exporting
the inclusive width. Build the current example and integrate all six channels
with the same host installations used above.

```sh
b=tests/results/current
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release
cmake --build "$b" --target hepcat-sm-current
python3 csource/sm_loop_hosts/currents.py --provider "$b/hepcat-sm-current" \
  --calchep "$CH" --madgraph "$MG" --output tests/results/current-hosts
```

Use `--process zup wud` for just one neutral and one charged current.
The default masses are 91.188 and 80.41900244575616 GeV, with
α = 1/132.507, αₛ = 0.118 and unit mixing for the indicated charged
currents. Override them at export with `--mz`, `--mw`, `--alpha` and
`--alpha_s`. The integrals and input parameters are recorded in
`widths.tsv` and `inputs.json`.

| Channel options | Massless flavors | Inclusive width per channel (GeV) |
| --- | --- | ---: |
| `zup`, `zcharm` | Z → u ū, c c̄ | 0.301014364587 |
| `zdown`, `zstrange` | Z → d d̄, s s̄ | 0.386012353901 |
| `wud`, `wcs` | W⁺ → u d̄, c s̄ | 0.708334547117 |

The inclusive weight already contains the final spin and color sum
and the initial spin average. The hosts integrate this constant over
the two-body measure with distinguishable daughters, giving Γ = weight / (16πM)
for parent mass M. CalcHEP
uses the physical particle names. MadEvent uses scalar labels for
the phase space and the physical parent mass. The exporter removes
the auxiliary amplitude calls, preserves the mass precision in the
generated Fortran parameter file and disables unweighted event output.

All six widths agreed with the analytic phase-space integral within
7.1 × 10⁻¹⁴ in CalcHEP and 1.71 × 10⁻⁸ in MadEvent, with the same
π convention as above. These checks cover normalization only. The
inclusive weight cannot predict a resolved jet distribution, accept
cuts on the daughter momenta or generate differential NLO events.

## Real gluon radiation and an invariant-mass jet cut

The separate driver `real_current.py` integrates each of the six
massless-quark channels on three-body phase space. Use the build directory
from the preceding example.

```sh
cmake --build "$b" --target hepcat-sm-current hepcat_sm_current
library="$b/libhepcat_sm_current.so"
if [ "$(uname)" = Darwin ]; then library="$b/libhepcat_sm_current.dylib"; fi
python3 csource/sm_loop_hosts/real_current.py --provider "$b/hepcat-sm-current" \
  --library "$library" --calchep "$CH" --madgraph "$MG" --ycut 0.1 \
  --output tests/results/current-real
```

Use `--process zup wud` for a shorter run. At each point the host passes
the quark and antiquark energy fractions, twice their energies in the
parent rest frame divided by its mass M, to `hepcat_current_real`.
Let R denote the real-emission weight and D the sum of local dipoles.
Count three resolved jets when every pair satisfies
`(p_i + p_j)^2 / M^2 > ycut`. The cut must lie strictly between 0 and 1/3.
Each host separately integrates three contributions.

| Piece in `real.tsv` | Integrand | Contribution |
| ---: | --- | --- |
| 0 | R − D | Inclusive finite remainder |
| 1 | R in the resolved region, zero elsewhere | Three-jet width |
| 2 | R outside the resolved region, minus D everywhere | Two-jet finite remainder |

The driver restores the minus sign for pieces 0 and 2 after integrating
their positive magnitudes. The last two pieces must sum to the first.
The normalized column divides by Γ₀ αₛ C_F / (2π), where Γ₀ is the
Born width and C_F is 4/3. The exact normalized inclusive remainder
is −1/2. The output `widths.tsv` adds the Born width and the finite
sum of the virtual and integrated dipole corrections to pieces 0 and
2. This gives the inclusive and two-jet NLO QCD widths. The resolved
three-jet rate first appears at this order.

The two hosts integrate the same HEPCAT provider. The MadEvent labels
stand for three distinct massless daughters. No unweighted events are
produced. The runs can reuse random sequences, so the individual errors
should not be combined as if the estimates were independent.
