# Direct Compton checks

The [MadLoop sampler](madloop.py) uses the actual incoming boson and
fermion. The incident boson is along positive $z$. The outgoing one
defines the positive $x$ direction in the scattering plane. Write
$t=(\cos\theta,0,-\sin\theta)$. For helicity $\lambda=\pm1$ the
transverse polarization vectors are $(-\lambda x-iy)/\sqrt{2}$
for the incoming boson and $(-\lambda t+iy)/\sqrt{2}$ for the
outgoing boson. Longitudinal states have positive energy.

For each of the nine ordered pairs from $A,Z,h$ and both fermion
charges, three MadLoop projects represent charged leptons, up quarks
and down quarks. The remaining flavors follow by permuting complete
weak doublets and all corresponding mass and Yukawa inputs. This
produces 162 physical reactions. The direct Born and pole calculations
in [terms.py](terms.py) use the physical external spinors and transfer
invariants. They share local on-shell variations with the
[annihilation checks](../../../checks/neutrino-boson-madloop/pair_terms.py).

Use the [independent setup](../inverse.md#independent-phase-space-points)
and a fresh working directory. For example, from the checkout run

~~~sh
d="$PWD/tests/SM-1-loop-inventory/scattering/compton"
out="$PWD/tests/results/compton-neutral"
mkdir -p "$out"
(cd "$out" && python3 -B "$d/madloop.py" "$MG5" "$UFO" --index 0)
python3 -B "$d/verify.py" "$out" --slots 0
~~~

Omit `--index 0` and `--slots 0` for all 54 projects. The verifier
accepts independent `work-N` directories as well. The CSV header
uses the boson pair and the incident fermion as the process key.
The two points are $(500,0.4)$ and $(800,-0.27)$ in center-of-mass
energy in GeV and cosine. The scales are $M_Z$ and $2M_Z$. Spins
are doubled in physical order. Fixed spins include the initial
color average. Empty spin fields denote the physical spin average.
The EW and QCD entries are the real and imaginary parts of
$2B^*V$ for the single pole and the finite term. The QCD columns
vanish for lepton scattering. The [host command](../../../../Documentation/Source/SM-loop-hosts.md#elastic-quark-transfer-and-compton-scattering)
generates a new angular sample for the requested cuts.

The other direct checks cover [charged vectors](../compton-w/)
and [external gluons](../compton-g/). Run `test_compton.py` for
the crossing and pole tests and `test_annihilation.py` for samples
of the original local subtractions.
