# Independent checks of one-loop sewing counts

Run these commands from the repository root with Python 3.8 or later.

```sh
python3 tests/checks/loop-inventory/reference.py --check
python3 tests/checks/loop-inventory/reference.py --links 'h A.+ A.-' 'W+ W-'
```

The first command recomputes `counts.csv` and tests a few counts by hand.
Running without arguments writes the full table to standard output.
With `--links`, the extra column groups links by species. Each charge pair
uses the alphabetically first name, so `W+ W+` denotes two charged W links.
Both charge assignments enter the count wherever the external labels allow
them. Columns for half weight and closed fermion loops count subsets of the
configurations in that row.

The test independently specifies the physical SM particle content with
diagonal quark mixing. It uses the 54 distinct cubic species combinations
and the four-Higgs product in model 1, plus the seven local gauge and
gauge-Higgs four-point products supplied by tree sewing. Every external
position has a distinct label. The two helicities of a massless vector
share one species for counting. Each local product counts once before
spin and color algebra. Some allowed products vanish after contraction.
These tests check the inventory and symmetry factors only.

## Counting by opening a link

Add a marked leaf and a root of conjugate species. Build open trees by
partitioning the remaining labels among the children of each join.
The marked leaf lies in exactly one child. Following that child records
the length and species of the path that closes when we pair the marked
leaf with the root. The other children are ordinary trees with known
multiplicities.

The one-point function is counted separately. At two or more external
legs, discard a loop with only one attached tree. Above two legs, also
discard a loop with exactly two attached trees if either is a single
external leg. This retains the two-point functions and insertions on
internal links, including those from single four-point products.

A closed path with k links can be opened at k places and traversed
in either direction. Each of its joins carries distinct external labels.
Only two symmetries survive these labels. A self-conjugate link can be
reversed at a single join, and identical parallel links can be exchanged
between two joins. Those configurations have k distinct openings and
weight 1/2. All others have 2k distinct openings and weight 1.
The test checks exact divisibility separately for each multiset of
link species.

For example, the h plus two photons case has two orientations for each
of nine charged fermions and for the W, or 20 length-three products.
The local two-photon, two-W product also gives one length-two product.
For six external Higgs bosons the length-six term contains
10 × 5! oriented assignments from the charged species, plus
2 × 5!/2 from the neutral Higgs and Z, giving 1,320.
