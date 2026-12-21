#!/usr/bin/env python3
"""Check the exported SM angular cut and normalization against signed-off MadLoop fixtures."""
import argparse
import csv
import ctypes
import json
import math
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('integration', type=Path, help='An hh to hh, AA or GG to AA integration output at 500 GeV')
    folder = p.parse_args().integration
    data = json.loads((folder/'inputs.json').read_text())
    higgs = data['legs'] == ['h']*4
    tables = {('h',)*4: ('closed-hhhh-madloop', 'hhhh'),('G','G','A','A'): ('gluon-boson-madloop', 'AA'),
              ('A','A','A','A'): ('neutral-boson-madloop', 'AAAA')}
    table, process = tables[tuple(data['legs'])]
    if data['energy_GeV'] != 500 or data['abs_cos_max'] != .8 or len(set(data['masses']))!=1:
        p.error('Expected the default 500 GeV and |cos(theta)| < 0.8')
    with (Path(__file__).parent/table/('hhhh.csv' if higgs else 'averaged.csv')).open() as f:
        ref, = [r for r in csv.DictReader(f) if (higgs or r.get('pair',r.get('process')) == process)
                and float(r['energy']) == 500 and float(r['cosine']) == -.4
                and math.isclose(float(r['mu']),data['model']['scale'],rel_tol=1e-13)]
    lib = ctypes.CDLL((folder/'provider/build/location').read_text())
    event = lib.hc_event
    event.argtypes = [ctypes.POINTER(ctypes.c_double)]
    event.restype = ctypes.c_double
    if higgs:
        part = lib.hc_event_part
        part.argtypes = [*event.argtypes, ctypes.c_int]
        part.restype = ctypes.c_double
        b, re, im = (float(ref[key]) for key in ('born', 're', 'im'))
        square = b*b+2*b*re
        if square >= 0:
            raise ValueError('The test must exercise a signed weight')
    else:
        square = float(ref['square'])
    for z in (.81, -.81, 1., -1., -.4):
        e = data['energy_GeV']/2
        k = math.sqrt(e*e-data['masses'][0]**2)
        x = k*math.sqrt((1-z)*(1+z))
        point = (ctypes.c_double*16)(e,0,0,k, e,0,0,-k, e,x,0,k*z, e,-x,0,-k*z)
        # The Monte Carlo weight includes 1/2! for identical daughters.
        actual = 2*event(point)
        expected = square if abs(z) < .8 else 0.
        if higgs:
            a, v = 2*part(point,1), 2*part(point,2)
            for value, target in [(a,(b+re)**2+im**2), (v,re**2+im**2), (a-v,square)]:
                if not math.isclose(value, target if abs(z)<.8 else 0., rel_tol=3e-8):
                    raise ValueError('Invalid integration component for hh to hh')
        if not math.isclose(actual, expected, rel_tol=3e-8):
            raise ValueError(f'cos(theta)={z}, got {actual} expected {expected}')
        print(f'cos(theta)={z:5g}  twice the event weight {actual:.16g}  expected {expected:.16g}')


if __name__ == '__main__':
    main()
