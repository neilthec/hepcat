"""Audit the small model-1 inventory without importing a production routine.

Run python3 -B tests/SM-1-loop-inventory/verify.py tests/results/sm-loop-inventory
from the checkout root. Only the Python standard library is needed.
"""
import csv
from itertools import combinations_with_replacement, combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'checks'/'loop-inventory'))
import reference as ref


def check(ok, text):
    if not ok:
        raise ValueError(text)


def table(directory, name):
    with (directory/name).open() as source:
        yield from csv.DictReader(source, delimiter='\t')


def charges(legs):
    """Electric charge in thirds, then six separately conserved doublet numbers."""
    totals = [0]*7
    for field in legs:
        if field in ('W+', 'W-'):
            totals[0] += 3 if field == 'W+' else -3
        for i, pair in enumerate(zip(ref.UP+ref.NU, ref.DOWN+ref.LEPTON)):
            for f, q in zip(pair, (2, -1) if i < 3 else (0, -3)):
                sign = (field == f) - (field == ref.bar(f))
                totals[i+1] += sign
                totals[0] += q*sign
    return totals


def basis(f):
    if f == 'h':
        return (0,)
    if f in ('Z', 'W+', 'W-'):
        return (-2, 0, 2)
    if f in ('A', 'G'):
        return (-2, 2)
    if f.lower() in ref.NU:
        return (-1,) if f in ref.NU else (1,)
    return (-1, 1)


def candidates():
    for size in (2, 3, 4):
        for legs in combinations_with_replacement(sorted(ref.species()), size):
            if not any(charges(legs)):
                yield ' '.join(legs)


def tree_support(legs):
    if len(legs) == 2:
        return False
    if any(legs == sorted(p) for p in ref.products()):
        return True
    if len(legs) == 4:
        # Choose a partner for leg zero, then try every internal species.
        join = ref.rules()
        for k in range(1, 4):
            left = join.get((legs[0], legs[k]), ())
            right = join.get(tuple(legs[1:k] + legs[k+1:]), ())
            if any(ref.bar(f) in right for f in left):
                return True
    return False


def verify(directory):
    rows = list(table(directory, 'families.tsv'))
    fields = {r['family'] for r in rows}
    independent = set(candidates())
    check(len(fields) == len(rows), 'Duplicate particle family')
    check(fields == independent, 'Charge support mismatch '+repr(sorted(fields ^ independent)))
    spins, crossings = set(), set()
    counts = 0
    for row in rows:
        name = row['family']
        legs = name.split()
        single_octet = legs.count('G') == 1 and not any(x.lower() in ref.QUARK for x in legs)
        check(single_octet == (row['role'] == 'one-adjoint'), 'Color mismatch '+name)

        check(bool(int(row['tree_support'])) == tree_support(legs), 'Born support '+name)

        # This independent algorithm starts with two marked tree leaves and
        # counts all ways to close their path. It does not invoke the planner.
        cuts = ref.inventory(name)
        for n in range(1, 5):
            wanted = cuts[n]['configurations']
            check(int(row['links'+str(n)]) == wanted, f'Cycle length {n} for {name}')
            counts += wanted
        check(int(row['amputated']) == sum(c['configurations'] for c in cuts.values()),
              'Total count '+name)
        for key in ('closed_fermion', 'half_weight'):
            check(int(row[key]) == sum(c[key] for c in cuts.values()), key+' '+name)

        if len(legs) == 2:
            check(not int(row['spin_slots']), 'Two-point function assigned external spins')
            continue
        before = len(spins)
        for h in product(*(basis(f) for f in legs)):
            labels = [f+('.+' if v > 0 else '.-') if f in ('A', 'G') else f
                      for f, v in zip(legs, h)]
            spins.add((name, ' '.join(labels), ' '.join(map(str, h))))
        check(len(spins)-before == int(row['spin_slots']), 'Spin count '+name)
        for k in range(1, len(legs)):
            for incoming in combinations(legs, k):
                outgoing = legs[:]
                for field in incoming:
                    outgoing.remove(field)
                crossings.add((name, incoming, tuple(sorted(map(ref.bar, outgoing)))))

    for row in table(directory, 'spins.tsv'):
        spins.remove((row['family'], row['all_incoming'], row['twice_helicities']))
    for row in table(directory, 'crossings.tsv'):
        family = row['family']
        legs = family.split()
        selected = [int(i)-1 for i in row['incoming_indices']]
        incoming = tuple(legs[i] for i in selected)
        outgoing = [ref.bar(f) for i, f in enumerate(legs) if i not in selected]
        check(row['incoming'] == ' '.join(incoming), 'Wrong incoming order '+family)
        check(row['outgoing'] == ' '.join(outgoing), 'Wrong outgoing order '+family)
        crossings.remove((family, incoming, tuple(sorted(outgoing))))
    check(not spins and not crossings, 'Missing spin or crossing')
    print(f'Confirmed charges, tree support, crossings, spin slots and {counts} configurations '
          f'in {len(rows)} families including the single-adjoint controls.')


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Supply the directory produced by hepcat-sm-loop-inventory')
    verify(Path(sys.argv[1]))
