# Model-1 scattering crossings at one loop

A particle family contains four all-incoming species. A two-to-two
reaction also specifies which two species are the beams. For example
the family `A A E e` supplies four reactions, photon fusion, annihilation
to photons, and scattering of a photon on an electron or a positron.
Each has its own phase space and initial-state average. Changing a beam
can also change the radiation and initial-state subtraction required.

From the checkout root, use the [one-loop build](../../../Documentation/Source/SM-one-loop-catalog.md#build-and-inspect)
and run

~~~sh
b=tests/results/sm-ir
d=tests/SM-1-loop-inventory/scattering
cmake --build "$b" --target hepcat-loop hepcat-sm-loop-inventory
python3 -B "$d/test_inventory.py"
python3 -B "$d/inventory.py" --build "$b" --check-guard > tests/results/scattering.tsv
~~~

The [audit](inventory.py) asks the C++ inventory for the physical
crossings and checks the count, outgoing conjugations and inverse
processes. It regenerates a separate `hepcat-loop --spinas` project
for each requested ordering and reads `process.tsv` and
`integration.json`. Temporary exports are deleted after inspection.
For a numerical comparison, match the exact crossing first and then
use the momentum order in the export for both programs.

| Model-1 support | Reactions | Matching integration export | Different crossing | No integration |
|---|---:|---:|---:|---:|
| With a tree | 1,407 | 257 | 1,150 | 0 |
| Without a tree | 146 | 34 | 92 | 20 |
| Separate single-adjoint controls | 198 | 0 | 0 | 198 |

These counts use the unflagged export. The `--check-guard` scan also
records the `initial_pair` status after requesting `--require-crossing`.
This adds 18 massive [inverse annihilation](inverse.md) reactions,
bringing the direct exports to 309, with 1,224 still giving a different
crossing. Runtime `--physical-order` choices for already generated
infrared-finite hosts are separate from these direct exports.

The 20 unavailable reactions are the crossings of `A A A h`, `A h h h`,
`A G G h` and the three neutrino pairs with two gluons. The exporter
reports a charge-reversal zero or a vanishing massless projection. The
audit records the reason without evaluating those amplitudes.
The 198 controls are excluded by color before numerical integration.

The constructor currently sorts each family in
[sm_loop_selectors.cpp](../../../csource/sm_loop_selectors.cpp).
[sm_loop_monte_carlo.cpp](../../../csource/sm_loop_monte_carlo.cpp)
selects the physical process for the two hosts. A matching point client
can exist separately. For example the three charged-lepton annihilation
reactions producing a W pair have a supplementary `ww` project while
the common host export uses W beams.

* `process` and `inverse` identify physical reactions with no duplicate
  row for a permutation within either the incident or the final pair.
* `all_incoming` gives the actual HEPCAT request with the beams first.
  `incoming_indices` selects them by one-based positions in `family`.
  `spinas_projects` lists only clients for the requested crossing.
* `exported_process` gives the actual reaction in the integration export.
  `host_status` records whether it matches. `provider` and `weight`
  are populated only for matching exports. Read the weight to distinguish
  squared loop amplitudes, finite interference and radiation calculations.
* `--require-complete` returns nonzero after writing the table if any
  candidate lacks a matching host, including the reported zeros.
  When `--check-guard` is present, it uses the `initial_pair` status.

No row certifies a numerical comparison with MadLoop or a native MadFKS
integration. In particular, never assign the integral for one reaction
to all crossings of its family.
