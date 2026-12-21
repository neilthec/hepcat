#!/usr/bin/env python3
"""Compile and exercise every available model-1 integration callback.

Run test_loop_list with --all-projects first and pass its stdout as --inventory.
This checks the event ABI, signs and cuts at sample points. Actual integration
and independent amplitude validation are separate tests.
"""
import argparse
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


def probe(folder):
    data = json.loads((folder/'inputs.json').read_text())
    lib = ctypes.CDLL((folder/'provider/build/location').read_text())
    event = lib.hc_event
    event.argtypes = [ctypes.POINTER(ctypes.c_double)]
    event.restype = ctypes.c_double
    if data['incoming_count'] == 1:
        w = event(None)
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

        w = event(point(-.4))
        if data['abs_cos_max'] < 1 and event(point(.81)) != 0:
            raise ValueError('Accepted a momentum outside the angular cut')
        if (w < 0) != (data.get('sampling') == 'coherent-minus-loop'):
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
    parser.add_argument('--part', type=int, choices=(0,1), help='Run just even or odd inventory indices')
    args = parser.parse_args()
    entries = [line.split()[1:] for line in args.inventory.read_text().splitlines()
               if line.startswith('host ')]
    if len(entries) != 441 or len({int(e[0]) for e in entries}) != 441:
        parser.error('Supply the complete test_loop_list --all-projects output')
    cases = [(i, legs) for i, status, *legs in entries if status == 'yes']
    if len(cases) != 104:
        parser.error('Check the changed inventory of integration channels')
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
