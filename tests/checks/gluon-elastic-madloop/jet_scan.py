#!/usr/bin/env python3
"""Combine measurements.cpp with two checked four-gluon virtual grids.

Changing the jet radius or subleading threshold leaves the two-body grid
unchanged. A different leading threshold needs a new angular integral.
"""
import argparse
import csv
import math
from pathlib import Path
import json
import sys

sys.dont_write_bytecode = True
from compare import check_inputs, paired_estimate


def virtual(directory):
    data = json.loads((directory/'inputs.json').read_text())
    check_inputs(data)
    cut, energy = data['abs_cos_max'], data['energy_GeV']
    if energy != 500:
        raise ValueError('The measurement scan uses 500 GeV')
    with (directory/'events.csv').open() as f:
        points = list(csv.DictReader(f))
    with (directory/'averaged.csv').open() as f:
        mg = list(csv.DictReader(f))
    if len(points) != len(mg) or len(points) != data['points']:
        raise ValueError('Incomplete angular scan')
    # Use the exported HEPCAT virtual. Check every contribution against
    # the independent MadLoop sample before folding in the jet selection.
    values = []
    for i, (h,m) in enumerate(zip(points,mg)):
        z = float(h['cosine'])
        j = z/(1-z)*(len(points)//2)*(1-cut)/cut
        if not (0<=z<cut and i//2<=j<i//2+1 and float(m['cosine'])==z
                and float(m['energy'])==float(h['energy'])==energy
                and math.isclose(float(m['mu']),data['model']['scale'],rel_tol=1.e-12)
                and float(h['born'])>0 and all(
                    abs(float(h[a])-float(m[b])) < 2.e-8*float(h['born'])
                    for a,b in zip(('born','virt','pole','double'),('born','re','ir_re','ir2_re')))):
            raise ValueError(f'Virtual input mismatch at sample {i}')
        values.append(float(h['virt'])*(1-z)**2/(1-cut))
    factor = 389379338.*cut/(32*math.pi*energy**2)
    value, error = paired_estimate(values)
    return energy/2*math.sqrt(1-cut**2), factor*value, factor*error


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('scan',type=Path,help='Tab-separated output of measurements.cpp')
    p.add_argument('reference',type=Path,nargs='+',help='Folders containing events.csv and averaged.csv')
    args = p.parse_args()
    grids = [virtual(d) for d in args.reference]
    with args.scan.open() as stream:
        rows = csv.DictReader(stream,delimiter='\t')
        writer = csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
        writer.writerow([*rows.fieldnames,'virtual_pb','virtual_error_pb','rate_pb','total_error_pb'])
        for row in rows:
            key = float(row['pt_GeV'])
            matches = [(v,e) for k,v,e in grids if math.isclose(k,key,rel_tol=1.e-12)]
            if len(matches)!=1:
                raise ValueError(f'Need exactly one virtual grid at leading pT={key}')
            n = {'count':2,'dijet':1}[row['measure']]
            v,e = matches[0]
            rate = float(row['sum_without_virtual_pb'])+n*v
            error = math.hypot(float(row['error_pb']),n*e)
            writer.writerow([*row.values(),n*v,n*e,rate,error])


if __name__=='__main__':
    main()
