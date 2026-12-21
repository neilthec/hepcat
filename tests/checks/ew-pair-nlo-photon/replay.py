#!/usr/bin/env python3
"""Replay a pair-mass cut with fresh MadGraph radiation and archived MadLoop virtual terms.

Run in an empty directory. The quadrature and soft subtraction are independent
of HEPCAT. This is a matched matrix-element comparison, not a MadFKS run.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import prepare
import rate

HERE = Path(__file__).resolve().parent


def reference(path, field, energy, key, expected):
    result = {}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            if row[key] != field or float(row['energy']) != energy:
                continue
            order = int(row['order'])
            if order in result:
                raise ValueError(f'Duplicate order {order} in {path}')
            result[order] = {k: float(v) for k, v in row.items() if k != key}
    if set(result) != set(expected) or not all(math.isfinite(x) for row in result.values()
                                               for x in row.values()):
        raise ValueError(f'Incomplete reference grid in {path}')
    return result


def check_inputs():
    # The archived virtual terms use these model 1 inputs. A changed mass
    # requires a fresh virtual calculation, even for an internal flavor.
    expected = dict(MD=.0047, MU=.00216, MS=.095, MC=1.3, MB=4.2, MT=172.5,
                    Me=.0005, MM=.105, MTA=1.777, MW=80.385, MH=125.,
                    MZ=80.385/math.sqrt(1-.474**2), aEWM1=4*math.pi/.31333**2)
    for name, value in expected.items():
        if not math.isclose(prepare.ordinary[name], value, rel_tol=1.e-14):
            raise ValueError(f'Regenerate virtual references for changed {name}')


def replay(field, energy, cut, order, photon, weak):
    born = photon['born']
    if (born <= 0 or abs(weak['born_pb'] - born) > 1.e-11*born or
            photon['mu'] != prepare.ordinary['MU_R'] or
            abs(weak['uv_pb']) + abs(photon['double_pole']) +
            abs(photon['virtual_pole'] + photon['real_pole']) > 1.e-11*born):
        raise ArithmeticError('Mismatched inputs or uncanceled poles')

    # H is the coefficient of dx/x. The real single pole equals -H/2.
    # The cut applies only to the photon recoil, since the Born and virtual
    # two-body events have pair mass equal to the full collision energy.
    h = -2*photon['real_pole']
    old = photon['min_mass']
    x_max = 1 - (cut/energy)**2
    x_old = 1 - (old/energy)**2
    soft = photon['soft'] + h*math.log(x_max/x_old)
    finite = rate.integrate_real(field, energy, h, order, order == 40, minmass=cut)
    if cut == old and abs(finite - photon['remainder']) > 5.e-10*born:
        raise ArithmeticError('MadGraph radiation did not reproduce the reference cut')
    total = math.fsum((born, photon['virtual'], soft, finite, weak['weak_pb']))
    if not math.isfinite(total):
        raise ArithmeticError('Nonfinite integrated rate')
    return dict(channel='e'+field, energy=energy, min_mass=cut, mu=photon['mu'],
                photon_order=order, weak_order=int(weak['order']), born_pb=born,
                photonic_virtual_pb=photon['virtual'], soft_pb=soft,
                remainder_pb=finite, weak_pb=weak['weak_pb'], nlo_ew_pb=total)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg5', type=Path, help='Clean MG5_aMC 3.8.1 installation')
    parser.add_argument('--field', choices=('m', 'b'), default='m')
    parser.add_argument('--energy', choices=rate.energies, type=int, default=500)
    parser.add_argument('--min-pair-mass', type=float, default=200.)
    args = parser.parse_args()
    field, energy, cut = args.field, args.energy, args.min_pair_mass
    if not max(prepare.ordinary['MH'], prepare.ordinary['MZ']) < cut < energy:
        parser.error('The cut must exclude zero-width neutral poles and lie below the beam-pair energy')
    check_inputs()
    photon = reference(HERE/'rates.csv', 'e'+field, energy, 'channel', (24, 40))
    weak = reference(HERE.parent/'ew-pair-nlo-madloop'/'rates.csv', field, energy, 'field', (16, 32, 64))
    prepare.mg.prepare(args.mg5.resolve())
    prepare.mg.model()
    prepare.mg.neutral_model()
    prepare.export(field, prepare.model(field), True)
    prepare.real_source(field)

    results = []
    for n, nw in ((24, 32), (40, 64)):
        result = replay(field, energy, cut, n, photon[n], weak[nw])
        results.append(result)
        print('EW rate (pb)', n, nw, result['nlo_ew_pb'], flush=True)
    drift = abs(results[0]['nlo_ew_pb'] - results[1]['nlo_ew_pb'])
    print('Change with quadrature order (pb)', drift)
    if drift > 5.e-9*results[1]['born_pb']:
        raise ArithmeticError('Increase quadrature order')
    with Path('replay.csv').open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(results[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(results)


if __name__ == '__main__':
    main()
