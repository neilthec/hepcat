#!/usr/bin/env python3
"""Integrated Z -> neutrino pair with the massive UV vertex inside MadLoop.

The ordinary electroweak UFO treats light fermions as massless in the UV
coefficients. Supply the independent on-shell variation at the model 1
parameters. MadLoop generates and combines Born, loop, R2 and UV terms.
The two-body phase space is integrated here, outside MadLoop.
"""
import argparse
import csv
from decimal import Decimal
from math import fsum, pi, sqrt
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import neutral


def ufo_number(value):
    # MG 3.8.1 writes numerical UFO literals with seven significant
    # figures in both precisions. Split off decimal residuals before
    # conversion, so the generated couplings retain the full shift.
    rest = Decimal.from_float(value)
    pieces = []
    while rest:
        part = format(rest, '.6e')
        pieces.append('(' + part + ')')
        rest -= Decimal(part)
    return '+'.join(pieces) or '0.'


def add_shifts(model, params):
    # This is a point-specific UFO for the Z decay at mu = MZ. The
    # variation multiplies the same left-handed coupling as GC_80.
    for field, mass in neutral.FLAVORS.values():
        pole, finite = neutral.shifts_neutrino.counterterm(params[mass], 1)
        tree = '(complex(0,1)*ee/(2.*sw*cw))'
        values = {-1: f'{tree}*({ufo_number(pole)})', 0: f'{tree}*({ufo_number(finite)})'}
        with (model/'CT_couplings.py').open('a') as out:
            out.write(f"""
UV_{field} = Coupling(name='UV_{field}', order={{'QED': 3}}, value={values!r})
""")
        with (model/'CT_vertices.py').open('a') as out:
            out.write(f"""
V_UV_{field} = CTVertex(name='V_UV_{field}',
    particles=[P.{field}__tilde__, P.{field}, P.Z],
    color=['1'], lorentz=[L.FFV2], loop_particles=[],
    couplings={{(0,0,0): C.UV_{field}}}, type='UV')
""")


def widths(name, params):
    field, mass = neutral.FLAVORS[name]
    neutral.physical.pair.generate(name, [
        'import model FullNeutral-full',
        f'generate z > {field} {field}~ [virt=QED]'])
    folder = neutral.compile_probe(name, uv_terms=2, phase=False)
    # Spin-averaged width in the rest frame. Use a two-point Gauss rule
    # in cos(theta) and the exact azimuthal integral. The two final
    # particles are distinct. Verify isotropy and both reduction orders.
    samples = []
    for angle in (-1/sqrt(3), 1/sqrt(3)):
        for mode in (4, 5):
            b, d, p, v = neutral.scan(name, folder, 1, angle, mode, False)[()]
            if max(abs(d), abs(p)) > 1.e-11*b:
                raise ArithmeticError(f'Uncanceled poles for {name}: {d}, {p}')
            samples.append((b, v))
    if any(abs(x-y) > 1.e-11*samples[0][0] for s in samples for x, y in zip(s, samples[0])):
        raise ArithmeticError('Rotation or reduction-order check failed')
    born, loop = [fsum(col)/(len(samples)*16*pi*params['MZ']) for col in zip(*samples)]
    return [name, params[mass], params['MZ'], born, loop, born + loop]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    args = parser.parse_args()
    table = neutral.prepare_model(args.mg, args.ufo)
    params = neutral.physical.inputs()
    add_shifts(table, params)
    with Path('widths.csv').open('w') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(['channel','mass','mz','born_GeV','interference_GeV','width_GeV'])
        for name in neutral.FLAVORS:
            row = widths(name, params)
            writer.writerow(row)
            print(*row, flush=True)


if __name__ == '__main__':
    main()
