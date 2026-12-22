#!/usr/bin/env python3
"""Compare angular denominator zeros to model exchange shells.

Read the TSV from audit-denominators.py. Work before choosing an angle.
Independent positive mass assignments distinguish, for example, a true
massless pole from a nearly massless fermion exchange. This is a structural
regression plus numerical mass tests, not an identity proof.
"""
import argparse
import ast
import csv
from collections import defaultdict
from decimal import Decimal as D, localcontext
from functools import lru_cache
from itertools import permutations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
catalog = runpy.run_path(str(HERE / "audit-exports.py"))
masses = catalog["masses"]()


def exchanges():
    result = defaultdict(set)
    path = HERE.parents[1] / "models/amps1.mdl"
    for line in path.read_text().splitlines()[4:]:
        fields = [x.strip().split(".")[0] for x in line.split("|")]
        if len(fields) >= 5 and not fields[3]:
            for a, b, c in permutations(fields[:3]):
                result[a, b].add(masses[c])
    return result


links = exchanges()


def linear(node, inputs):
    """Return exact angular degree zero or one. Never execute the input."""
    if isinstance(node, ast.Constant) and type(node.value) is int:
        return D(node.value), D(0)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        a, b = linear(node.operand, inputs)
        return -a, -b
    if isinstance(node, ast.Name):
        if node.id == "LoopCosTheta":
            return D(0), D(1)
        return inputs[node.id], D(0)
    if not isinstance(node, ast.Subscript) or not isinstance(node.value, ast.Name):
        raise ValueError("Unknown denominator syntax")
    name = node.value.id
    args = node.slice.elts
    if name == "ModelParameter":
        if len(args) != 3 or any(not isinstance(v, ast.Constant) for v in args):
            raise ValueError("Expected a model parameter")
        return inputs[args[0].value], D(0)
    operands = [linear(x, inputs) for x in args]
    if name == "Plus":
        return tuple(map(sum, zip(*operands)))
    if name == "Times":
        c, d = D(1), D(0)
        for a, b in operands:
            if b and d:
                raise ValueError("Nonlinear angle in inverse factor")
            c, d = a*c, a*d+b*c
        return c, d
    (a, b), (u, v) = operands
    if b or v:
        raise ValueError("Angle inside denominator power")
    if name == "Power":
        return (a.sqrt() if u == D(".5") else a**u), D(0)
    if name == "Rational":
        return a/u, D(0)
    raise ValueError("Unknown head " + name)


def zeros(order, inputs):
    # A loop correction at one end can induce a coupling absent at tree
    # level. There must be at least one elementary end at this order.
    s = inputs['LoopS']
    # LoopCosTheta is measured from beam 1 to daughter 3. Exchanging
    # daughters reverses the angle. Crossing a beam changes the process.
    i, j, third, fourth = order.split()
    for k, l, sign in ((third, fourth, 1), (fourth, third, -1)):
        a, b, c, d = (inputs[masses[f]]**2 for f in (i, j, k, l))
        for name in links[i, k] | links[j, l]:
            lam = ((s-a-b)**2-4*a*b)*((s-c-d)**2-4*c*d)
            z = ((s+a-b)*(s+c-d)-2*s*(a+c-inputs[name]**2))/lam.sqrt()
            yield (i, j, k, l, name, sign), sign*z


@lru_cache(None)
def check(order, base):
    tree = ast.parse(base, mode='eval').body
    possible = None
    for n in range(3):
        inputs = {key: D((i+2)**(n+1)+5*i+3)
                  for i, key in enumerate(sorted(set(masses.values())))}
        inputs['0'] = D(0)
        inputs['LoopS'] = D((11+n)*max(inputs.values()))**2
        a, b = linear(tree, inputs)
        if not b:
            raise ValueError("Vanishing slope")
        choices = {key for key, z in zeros(order, inputs) if abs(a/b+z) < D("1e-38")}
        possible = choices if possible is None else possible & choices
    if not possible:
        raise ValueError(f"No model exchange matches {order}: {base}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('report', type=Path)
    args = parser.parse_args()
    angular, seen = set(), set()
    orders = {}
    count = 0
    with localcontext() as ctx, args.report.open() as stream:
        ctx.prec = 55
        for row in csv.DictReader(stream, delimiter='\t'):
            key = (row['family'], row['selector'])
            seen.add(key)
            order = row.get('incoming_order') or ''
            labels = row['family'].split()
            if len(labels) == 4:
                if sorted(order.split()) != sorted(labels):
                    raise ValueError(f'Missing or invalid leg order for {key}. Rerun audit-denominators.py')
                if orders.setdefault(key, order) != order:
                    raise ValueError(f'Inconsistent leg order for {key}')
            if "LoopCosTheta" in row['base']:
                if len(labels) != 4:
                    raise ValueError(f'Unexpected scattering angle for {key}')
                check(order, row['base'])
                angular.add(key)
                count += 1
    expected = set(catalog['samples']([2, 3, 4], None))
    if expected != seen or not count:
        raise ValueError("Missing examples or mismatched denominator report")
    print(f'{len(seen)} examples. {count} angular factors in {len(angular)} examples matched.')


if __name__ == '__main__':
    main()
