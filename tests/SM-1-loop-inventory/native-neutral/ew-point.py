#!/usr/bin/env python3
"""Compare native EW exports to independent standalone MadLoop at three angles.

Pass one or more completed EW export directories. Run --qp for the
high-precision comparison. Preserve the generated integration directories.
"""
import argparse
import csv
from pathlib import Path
import runpy
import shutil
import tempfile

from ew import BEAMS, HERE, QUARKS, reference_gs


POINTS = runpy.run_path(str(HERE.parent/'native-yukawa/ew-point.py'))
FIELDS = {'emep': 'e', 'mummup': 'm', 'tamtap': 'l',
          **{q+q+'x': q for q in QUARKS}}


def lookup():
    """Map the native process order to the standalone reference indices."""
    neutral = 'neutral-charged-madloop'
    charged = 'charged-current-boson-madloop'
    bosons = 'charged-boson-madloop'
    finals = {**FIELDS, 'vevex': 'ne', 'vmvmx': 'nm', 'vtvtx': 'nl'}
    for beam in BEAMS:
        for final, field in FIELDS.items():
            yield (beam.lower(), final), (neutral, beam, field)
        yield (beam.lower(), 'wpwm'), (bosons, beam+'W+W-', 'W+')
    for final, field in finals.items():
        yield ('wpwm', final), (charged, 'W+W-', field)
    yield ('wpwm', 'wpwm'), (bosons, 'W+W-W+W-', 'W+')
    for other in 'AZh':
        for field, a, b in [('ne', 've', 'e'), ('nm', 'vm', 'mu'), ('nl', 'vt', 'ta'),
                            ('u', 'u', 'd'), ('c', 'c', 's'), ('t', 't', 'b')]:
            plus, minus = ('p', 'm') if field.startswith('n') else ('x', '')
            # MadFKS can choose the opposite final-state order from
            # standalone MadLoop for W beams. The sign of cos(theta)
            # must then follow the same tagged leg.
            for final in (a+b+plus, b+plus+a):
                yield ('wp'+other.lower(), final), (charged, 'W+'+other, field)
            for final in (a+'x'+b+minus, b+minus+a+'x'):
                yield ('wm'+other.lower(), final), (charged, 'W-'+other, field.capitalize())


def scan_points(path, beam, field, order):
    """Read an independent standalone MadLoop virtual.csv from radiation-survey."""
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    if not rows or any((r['process'],r['field']) != (beam, field) for r in rows):
        raise ValueError('Mismatched standalone virtual scan')
    if len({(r['energy'],r['cosine'],r['mu']) for r in rows}) != len(rows):
        raise ValueError('Repeated scan point')
    sector = 'ew' if order == 'QED' else 'qcd'
    return [dict(row,ir_re=row[sector+'_single'],re=row[sector+'_finite']) for row in rows]


def replay(folder, qp, order, scan=None):
    sub, = (folder/'SubProcesses').glob('P0_*')
    if 'call os_ew_shift(' not in (sub/'BinothLHA.f').read_text():
        raise ValueError('Expected an EW export with the independent local shift')
    _, initial, final = sub.name.split('_')
    directory, beam, field = dict(lookup())[initial, final]
    filename = 'ew-averaged.csv' if order == 'QED' else 'qcd-averaged.csv'
    if field == 'W+':
        if order != 'QED':
            raise ValueError('Expected an electroweak correction to the W pair')
        filename = 'averaged.csv'
    if scan is not None:
        rows = scan_points(scan, beam, field, order)
    else:
        with (HERE.parents[1]/'checks'/directory/filename).open() as stream:
            rows = [{**r, 'field': field} for r in csv.DictReader(stream)
                    if (r['process'], r.get('field', 'W+')) == (beam, field)]
        if len(rows) != 3:
            raise ValueError('Expected three independent angles')
    POINTS['build'](sub, qp, gs=reference_gs() if order == 'QCD' else None)
    print('beam field E cos(theta) MadLoop_status |dBorn|/B |dpole|/B |dfinite|/B')
    swapped = 'call os_ew_shift(p(:,(/1,2,4,3/)),' in (sub/'BinothLHA.f').read_text()
    for row in rows:
        actual = dict(row, cosine=str(-float(row['cosine']))) if swapped else row
        POINTS['compare'](sub, actual, qp)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('export', type=Path, nargs='+')
    parser.add_argument('--qp', action='store_true', help='Force the native QP rescue test')
    parser.add_argument('--order', choices=('QED', 'QCD'), default='QED')
    parser.add_argument('--virtual', type=Path, help='Replay the standalone MadLoop virtual.csv scan')
    args = parser.parse_args()
    for original in args.export:
        original = original.resolve()
        with tempfile.TemporaryDirectory(dir=original.parent, prefix='ew-probe-') as work:
            folder = Path(work)
            for name in ('SubProcesses', 'Source', 'Cards', 'lib'):
                shutil.copytree(original/name, folder/name, symlinks=True)
            try:
                replay(folder, args.qp, args.order, args.virtual)
            except Exception:
                archive = Path(tempfile.mkdtemp(dir=original.parent, prefix='ew-probe-failed-'))
                for log in folder.glob('SubProcesses/P0_*/ew-point-*.log'):
                    shutil.copyfile(log, archive/log.name)
                print('Native replay failed. Logs retained in', archive, flush=True)
                raise


if __name__ == '__main__':
    main()
