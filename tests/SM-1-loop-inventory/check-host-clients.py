#!/usr/bin/env python3
"""Compile and exercise every available model-1 integration callback.

Run test_loop_list with --all-projects first and pass its stdout as --inventory.
This checks the event ABI, signs and cuts at sample points. Actual integration
and independent amplitude validation are separate tests.
"""
import argparse
import csv
import ctypes
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]


def reference(data):
    """MadLoop comparisons for the finite two-body channels, before cuts."""
    if data.get('radiation'):
        return .4, None
    if data['incoming_count'] != 2 or data['provider'] == 'pair_closed':
        return -.4, None
    a,b,c,d = data['legs']
    table, file, labels = {
        'gluon_fusion': ('gluon-boson', 'averaged', dict(pair=c+d)),
        'gluon_current': ('gluon-current', 'averaged', dict(pair='g'+d)),
        'gluon_lepton': ('gluon-lepton', 'averaged', dict(field=c)),
        'neutral_boson': ('neutral-boson', 'averaged', dict(process=a+b+c+d)),
        'neutral_elastic': ('neutral-elastic', 'averaged', dict(process=a+b+c+d)),
        'neutrino_boson': ('neutrino-boson', 'tree-averaged' if data['weight'].startswith('Born')
                           else 'induced-averaged', dict(process=a+b,field=c)),
        'neutral_pair': ('neutral-pair', 'averaged', dict(beam=a,field=c)),
        'exchange_pair': ('exchange-pair', 'neutrino-averaged', dict(beam=a,field=c)),
        'four_higgs': ('closed-hhhh', 'hhhh', {}),
    }[data['provider']]
    with (ROOT/'tests/checks'/(table+'-madloop')/(file+'.csv')).open() as stream:
        matches = [row for row in csv.DictReader(stream)
                   if all(row[k]==v for k,v in labels.items())
                   and float(row['energy']) == data['energy_GeV']
                   and math.isclose(float(row['mu']), data['model']['scale'], rel_tol=1e-13)]
    if table == 'closed-hhhh':
        matches = [r for r in matches if float(r['cosine']) == -.4]
    row, = matches
    if 'square' in row:
        value = float(row['square'])
    elif table == 'closed-hhhh':
        born = float(row['born'])
        value = born*(born+2*float(row['re']))
    else:
        value = float(row['born']) + float(row['re'])
    return float(row['cosine']), value/(2 if c==d else 1)


def width_reference(data, w):
    a,b,c = data['legs']
    if data['provider'] == 'neutral':
        with (ROOT/'tests/checks/neutral-massive-madloop/widths.csv').open() as stream:
            row, = [r for r in csv.DictReader(stream) if r['channel']==b]
        expected = float(row['width_GeV'])
    elif data['provider'] == 'radiative':
        with (ROOT/'tests/checks/sm-loop-native-widths.csv').open() as stream:
            row, = [r for r in csv.DictReader(stream) if r['channel']==b+c]
        expected = float(row['width_GeV'])
    else:
        return
    m,x,y = data['masses']
    phase = math.sqrt((1-((x+y)/m)**2)*(1-((x-y)/m)**2))
    actual = w*phase/(16*math.pi*m*(2 if b==c else 1))
    check(actual, expected, 5e-8 if data['provider']=='radiative' else 3e-10)


def check(actual, expected, tolerance):
    print('Reference',expected,'relative difference',abs(actual/expected-1),flush=True)
    if not math.isclose(actual,expected,rel_tol=tolerance):
        raise ValueError(f'Host gave {actual}, expected {expected}')


def probe(folder):
    data = json.loads((folder/'inputs.json').read_text())
    lib = ctypes.CDLL((folder/'provider/build/location').read_text())
    event = lib.hc_event
    event.argtypes = [ctypes.POINTER(ctypes.c_double)]
    event.restype = ctypes.c_double
    if data['incoming_count'] == 1:
        w = event(None)
        width_reference(data, w)
        signed = data['legs'] in (['h','d','D'], ['h','u','U'])
        if (w < 0) != signed:
            raise ValueError('Unexpected fixed-order sign')
    else:
        roots = data['energy_GeV']
        m1,m2,m3,m4 = data['masses']

        def pair(a,b,z):
            e = (roots*roots+(a-b)*(a+b))/(2*roots)
            k = math.sqrt((e-a)*(e+a))
            x = k*math.sqrt((1-z)*(1+z))
            return [e,x,0,k*z,roots-e,-x,0,-k*z]

        def point(z):
            return (ctypes.c_double*16)(*pair(m1,m2,1), *pair(m3,m4,z))

        z, expected = reference(data)
        w = event(point(z))
        if expected is not None:
            check(w, expected, 1e-7)
        if data['abs_cos_max'] < 1 and event(point(.81)) != 0:
            raise ValueError('Accepted a momentum outside the angular cut')
        if data.get('sampling') != 'signed smooth' and (w < 0) != (data.get('sampling') == 'coherent-minus-loop'):
            raise ValueError('Unexpected scattering sign')
    if not math.isfinite(w) or not w:
        raise ValueError(f'Expected a finite nonzero weight, observed {w}')
    print('Checked', *data['legs'], w, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inventory', type=Path, required=True)
    parser.add_argument('--build', type=Path, required=True)
    parser.add_argument('--spinas', type=Path, default=ROOT.parent/'spinas')
    parser.add_argument('--scratch', type=Path, default=ROOT/'tests/results/host-checks')
    parser.add_argument('--case', type=int, action='append', help='Only run this inventory index, repeatable')
    parser.add_argument('--part', type=int, choices=(0,1), help='Run just even or odd inventory indices')
    args = parser.parse_args()
    entries = [line.split()[1:] for line in args.inventory.read_text().splitlines()
               if line.startswith('host ')]
    if len(entries) != 441 or len({int(e[0]) for e in entries}) != 441:
        parser.error('Supply the complete test_loop_list --all-projects output')
    cases = [(i, legs) for i, status, *legs in entries if status == 'yes']
    if len(cases) != 325:
        parser.error('Check the changed inventory of integration channels')
    if args.case:
        if set(args.case) - {int(i) for i, _ in cases}:
            parser.error('Requested an unavailable integration')
        cases = [(i,l) for i,l in cases if int(i) in args.case]
    args.scratch.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(dir=args.scratch.resolve()))
    print('Logs', run, flush=True)
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    bad = []
    passed = 0
    for i, legs in cases:
        if args.part is not None and int(i) % 2 != args.part:
            continue
        folder = run/i
        print(i, *legs, flush=True)
        with (run/(i+'.log')).open('w') as log:
            try:
                for cmd in ([args.build/'hepcat-loop', ROOT/'models', *legs, '--spinas',folder],
                            [sys.executable,'-B',folder/'run_hosts.py','--build',args.build,
                             '--models',ROOT/'models','--spinas',args.spinas,'--build-only'],
                            [sys.executable,'-B',__file__,'--probe',folder/'integration']):
                    subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=600)
            except (subprocess.CalledProcessError, subprocess.TimeoutExpired):
                print('Failed',i,flush=True)
                bad.append(i)
                continue
            passed += 1
            shutil.rmtree(folder)
    print('Passed',passed,'failed',bad)
    if bad:
        raise SystemExit(1)


if __name__ == '__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--probe':
        probe(Path(sys.argv[2]))
    else:
        main()
