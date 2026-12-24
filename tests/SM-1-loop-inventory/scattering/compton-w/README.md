# Charged vector and fermion scattering

The [physical inventory](../compton-fks/w_channels.py) gives 192
reactions. For either $W$ charge, [order.py](order.py) groups
the three generations into 16 lepton and 16 quark projects. Twelve
in each group convert the $W$ to a neutral boson or reverse this
reaction. Four are elastic. The order of the columns and helicities
matches the [neutral Compton test](../compton/). The label `W+_A`
means an incident $W^+$ and an outgoing photon. Only the active
neutrino helicity enters the spin sum. The script also checks that
the other helicity is zero in MadLoop.

The [on-shell variation](terms.py) orders a charged external field
first in the local coupling variation. For elastic scattering the
$W^+$ enters before the $W^-$ after crossing both bosons to the
incoming side. The external spinors and wave functions are those of
the requested reaction. The soft pole includes a timelike phase
for two incident or two outgoing charges.

With the [independent setup](../inverse.md#independent-phase-space-points)
select a single slot or omit `--index 0` to run all 64 projects.

~~~sh
d="$PWD/tests/SM-1-loop-inventory/scattering/compton-w"
out="$PWD/tests/results/compton-w"
mkdir -p "$out"
(cd "$out" && python3 -B "$d/madloop.py" "$MG5" "$UFO" --index 0)
python3 -B "$d/test_w_crossings.py"
~~~

Use `../compton/compare_points.py` with `--charged-vector` to
compare a completed grid against the separately built client.

For the optional [MadLoop integration check](virtual.py) use
[the same survey flags](../../../../Documentation/Source/SM-loop-hosts.md#elastic-quark-transfer-and-compton-scattering).
The sampler uses two uniform samples per angular stratum and the
physical masses at all four positions. The relative normalization
of the W beam and the photon beam changes with the crossing. A
neutrino beam has one active spin. The color dipole for \(W^+b\to
\gamma t\) connects the incoming bottom and the outgoing top.
