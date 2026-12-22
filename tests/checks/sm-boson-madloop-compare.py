#!/usr/bin/env python3
"""Evaluate an exported boson-beam SPINAS project at the MadLoop MC angles."""
import argparse
import csv
import ctypes
import json
import math
from pathlib import Path


def match(hepcat, reference):
    legs = hepcat['legs']
    p = reference['parameters']
    model = hepcat['model']
    if (hepcat['provider'] not in ('charged_boson', 'boson_pair') or
            (legs[0]+legs[1], legs[2]) != (reference['channel'], reference['field']) or
            hepcat['widths'] != 0 or hepcat['pdf'] or
            hepcat['energy_GeV'] != reference['energy'] or
            hepcat['abs_cos_max'] != reference['cut']):
        raise ValueError('Incident pair, field, energy, widths, PDFs or acceptance differ')
    actual = [*hepcat['masses'], *model['fermions'], model['mz'], model['mw'], model['mh'],
              model['scale'], model['alpha'], model['alpha_s']]
    expected = [*reference['masses'], *(p[name] for name in 'MT MB MC MS MU MD Me MM MTA'.split()),
                p['MZ'], p['MW'], p['MH'], p['MU_R'], 1/p['aEWM1'],
                reference['strong_coupling']**2/(4*math.pi)]
    if len(actual) != len(expected) or any(not math.isclose(a,b,rel_tol=1.e-12)
                                            for a,b in zip(actual,expected)):
        raise ValueError('Incompatible external masses, model inputs or scale')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--madloop', type=Path, required=True, help='sm-boson-madloop-mc output')
    parser.add_argument('--host', type=Path, required=True, help='run_hosts.py output')
    parser.add_argument('--output', type=Path, help='Write a fresh CSV of the host coefficients')
    args = parser.parse_args()
    reference = json.loads((args.madloop/'inputs.json').read_text())
    hepcat = json.loads((args.host/'inputs.json').read_text())
    match(hepcat, reference)
    with (args.madloop/'virtual.csv').open() as src:
        grid = list(csv.DictReader(src))
    if len(grid) != reference['points'] or len({float(row['cosine']) for row in grid}) != len(grid):
        raise ValueError('Incomplete or duplicated angle grid')
    path = Path((args.host/'provider/build/location').read_text().strip()).resolve(strict=True)
    if not path.is_relative_to(args.host.resolve()):
        raise ValueError('Rebuild the provider in the chosen host directory')
    lib = ctypes.CDLL(str(path))
    evaluate = lib.hc_coefficients
    evaluate.argtypes = [ctypes.c_double,ctypes.POINTER(ctypes.c_double)]
    evaluate.restype = ctypes.c_int
    peak = [0.]*4
    results = []
    for row in grid:
        energy,z = float(row['energy']),float(row['cosine'])
        if (row['process'] != reference['channel'] or row['field'] != reference['field'] or
                energy != reference['energy'] or not abs(z) < reference['cut'] or
                float(row['mu']) != reference['parameters']['MU_R']):
            raise ValueError(f'Inconsistent grid at {energy}, {z}')
        output = (ctypes.c_double*7)()
        if evaluate(z,output) or not all(map(math.isfinite,output)):
            raise ValueError(f'Invalid host result at {z}')
        born = float(row['born'])
        if not born > 0:
            raise ValueError(f'Vanishing Born normalization at {z}')
        virt = float(row['ew_finite']) + float(row['qcd_finite'])
        pole = float(row['ew_single']) + float(row['qcd_single'])
        for column,(a,b) in enumerate(zip((output[0],output[1],output[2],output[4]),
                                           (born,virt,pole,-pole))):
            residual = abs(a-b)/born
            if not residual <= 2.e-8:
                raise ValueError(f'Column {column} at cos(theta)={z} has residual {residual}')
            peak[column] = max(peak[column],residual)
        results.append([energy,z,*output])
    if args.output:
        with args.output.open('x') as out:
            writer = csv.writer(out,lineterminator='\n')
            writer.writerow('energy cosine born virt pole soft real_pole rem total'.split())
            writer.writerows(results)
    print('Compared',len(grid),'MadLoop events. Peak residuals normalized to each Born')
    for key,x in zip(('Born','finite virtual','virtual pole','integrated real pole'),peak):
        print(key,x)


if __name__ == '__main__':
    main()
