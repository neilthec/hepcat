#!/usr/bin/env python3
"""Integrate the matched MadLoop and external on-shell contributions."""
import csv
from math import fsum, pi, sqrt
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import probe
from assemble import rows

HERE = Path(__file__).resolve().parent
WEAK = HERE.parent/'ew-pair-weak-madloop'
SEA = HERE.parent/'ew-fermion-pair-madloop'
REF = HERE.parent/'ew-pair-weak-reference'


def reference(file, field, energy):
    result = {r['costheta']: r for r in rows(file)
              if r['channel']=='e'+field and r['energy']==energy}
    if len(result)!=7:
        raise ValueError(f'Missing comparison grid for {field}, {energy}, {file}')
    return result


def quadratic(table, name, born):
    # Only for the integrated two-point and local terms. No extrapolation
    # from the published grid of the non-polynomial box contributions.
    mid = table[0.][name]
    odd = (table[.79][name]-table[-.79][name])/(2*.79)
    even = (table[.79][name]+table[-.79][name]-2*mid)/(2*.79**2)
    polynomial = lambda u: mid+u*(odd+u*even)
    for u, r in table.items():
        if abs(r[name]-polynomial(u))>1.e-12*born:
            raise ArithmeticError('Nonlocal angular dependence in '+name)
    return polynomial


def integrate(field, energy, p, raw, warped=False):
    ct = reference(REF/'feynman.csv', field, energy)
    sea = reference((SEA/'neutral.csv' if field=='t' else WEAK/'closed.csv'), field, energy)
    old = reference(WEAK/'combined.csv', field, energy)
    scale = ct[0.]['born']
    born = quadratic(ct, 'born', scale)
    subtract = quadratic(ct, 'qed_local', scale)
    shift = quadratic(ct, 'ct_finite', scale)
    pole = quadratic(ct, 'ct_uv', scale)
    closed = quadratic(sea, 'finite', scale)
    closed_uv = quadratic(sea, 'renormalized_pole', scale)
    for u,r in sea.items():
        if r['mu']!=p['MU_R'] or abs(r['born']-born(u))>1.e-12*scale:
            raise ValueError('Different closed-loop parameters')

    def point(u):
        r = raw[energy, u]
        tree = r['born']
        if r['mu']!=p['MU_R'] or abs(tree-born(u))>1.e-12*scale:
            raise ValueError('Different MadLoop parameters')
        op = r['finite']-subtract(u)+shift(u)
        uv = fsum([r['single_pole'],pole(u),closed_uv(u)])
        if max(abs(uv),abs(r['double_pole']))>1.e-10*scale:
            raise ArithmeticError(f'Uncanceled pole {field} {energy}, {u}: {uv/scale}')
        if u in old and abs(op+closed(u)-old[u]['finite'])>1.e-11*scale:
            raise ArithmeticError('Inconsistent point with previous scan')
        return tree,op,closed(u),uv

    for anchor in (-.79, 0., .3, .79):
        point(anchor)
    bi = sqrt(1-4*(p['Me']/energy)**2)
    bf = sqrt(1-4*(p[probe.boxes.FINAL[field][1]]/energy)**2)
    factor = 389379338*bf/(32*pi*energy**2*bi)
    for n in probe.ORDERS:
        x,w = zip(*probe.quadrature(n, warped))
        columns = zip(*(point(float(u)) for u in x))
        b, op, sea_term, uv = (factor*fsum(a*b for a,b in zip(w,y)) for y in columns)
        yield field,energy,n,b,op,sea_term,op+sea_term,uv


def samples(field, warped):
    file = ('warped-' if warped else 'raw-')+field+'.csv'
    expected = list(probe.grid(warped))
    data = list(rows(file))
    if len(data)!=len(expected):
        raise ValueError('Missing or repeated MadLoop points in '+file)
    seen = {}
    for point, row in zip(expected, data):
        e, u = point
        # Different numpy releases can shift a node by a few ulps.
        if e!=row['energy'] or abs(u-row['cosine'])>3.e-15 or point in seen:
            raise ValueError('Unexpected MadLoop point in '+file)
        seen[point] = row
    return seen


if __name__=='__main__':
    p = probe.boxes.physical.inputs()
    output = Path('rates.csv.partial')
    with output.open('w') as out:
        writer = csv.writer(out,lineterminator='\n')
        writer.writerow('field energy order born_pb weak_open_pb closed_pb weak_pb uv_pb'.split())
        for field in 'tbm':
            raw = samples(field, False)
            warped = samples(field, True)
            for energy in sorted(probe.ENERGIES):
                linear = list(integrate(field,energy,p,raw))
                values = list(integrate(field,energy,p,warped,True))
                writer.writerows(values)
                print('linear vs transformed / Born', field, energy,
                      [(x[6]-y[6])/x[3] for x,y in zip(linear,values)])
                a,b = values[-2:]
                delta = abs(b[6]-a[6])/b[3]
                print(field, energy, b[6], 'pb, final change / Born', delta)
                if delta > 2.e-9:
                    raise ArithmeticError('Insufficient angular resolution')
    output.replace('rates.csv')
