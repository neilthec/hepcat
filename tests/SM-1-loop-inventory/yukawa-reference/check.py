#!/usr/bin/env python3
"""Compare an independent CT replacement with the Born derivative prediction."""
import argparse
import csv
from itertools import product
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CHECKS = HERE.parents[1]/'checks'
# The offline comparison needs only the standard library. Keep UFO
# generation and its Python dependencies out of ordinary CTest runs.
MASS = {q:'M'+q for q in 'udscb'}
MASS['t']='Mtp'
INPUT = {}
for line in (HERE.parents[2]/'models/vars1.mdl').read_text().splitlines():
    key, _, rest = line.partition('|')
    if key.strip() in (*MASS.values(),'GG','MW','SW'):
        INPUT[key.strip()]=float(rest.split('|')[0])
GS = INPUT['GG']
MU_Y = 500.
with (HERE.parent/'yukawa-inputs/crundec.tsv').open() as src:
    running, = [r for r in csv.DictReader(src,delimiter='\t') if float(r['scale_GeV'])==MU_Y]

HEADER = 'process field energy cosine mu mu_y ratio born os_re ms_re ir_re double_re'.split()


def records(path):
    rows = {}
    with path.open() as source:
        reader = csv.DictReader(source)
        if reader.fieldnames != HEADER:
            raise ValueError('Unexpected CSV format')
        for row in reader:
            key = (row['process'],row['field'],*map(float,(row[k] for k in HEADER[2:7])))
            if key in rows:
                raise ValueError('Duplicate reference row')
            rows[key] = tuple(float(row[k]) for k in HEADER[7:])
    return rows


def read_scan(directory,scheme):
    rows = {}
    for channel in ('hhb','hht','Ahb','Aht'):
        with (directory/f'{channel}-{scheme}'/'raw.csv').open() as f:
            for process,field,*data in csv.reader(f):
                key = (process,field,*map(float,data[:5]))
                if key in rows:
                    raise ValueError('Duplicate MadLoop point')
                rows[key] = tuple(map(float,data[5:]))
    return rows


def combine(directory):
    os = read_scan(directory,'os')
    ms = read_scan(directory,'ms')
    if os.keys()!=ms.keys():
        raise ValueError('Mismatched MadLoop inputs')
    rows = {}
    for key,(born,v,p,d) in os.items():
        born2,w,p2,d2 = ms[key]
        if not all(map(math.isfinite,(born,born2,p,p2,v,w))):
            raise ValueError('Non-finite paired MadLoop point')
        if max(abs(born-born2),abs(p-p2))>=1.e-12*born or d!=0 or d2!=0:
            raise ValueError('The scheme change altered the Born or the poles')
        rows[key] = (born,v,w,p,d)
    return rows


def check(rows):
    with (CHECKS/'neutral-charged-madloop/qcd-averaged.csv').open() as source:
        old = {(r['process'],r['field'],float(r['energy']),float(r['cosine']),float(r['mu'])):
               tuple(float(r[k]) for k in ('born','re','ir_re')) for r in csv.DictReader(source)}
    errors = dict(born=0.,os_finite=0.,os_pole=0.,soft=0.,ct=0.,single=0.)
    if len(rows)!=108:
        raise ValueError('Expected 108 points')
    for process,field in product(('hh','Ah'),'udscbt'):
        m = INPUT[MASS[field]]
        delta = GS**2/(4*math.pi**2)*(4/3+2*math.log(MU_Y/m))
        grid = [key for key in old if key[:2]==(process,field)]
        if len(grid)!=3:
            raise ValueError('Expected three archived MadLoop points per process')
        for base in grid:
            e = base[2]
            if not math.isclose(base[4],INPUT['MW']/math.sqrt(1-INPUT['SW']**2),rel_tol=1.e-14):
                raise ValueError('Inconsistent reference scale')
            ratios=(1.,.7,float(running[field+'_GeV'])/m)
            points = {r:rows[(*base,MU_Y,r)] for r in ratios}
            b0,v0,p0 = old[base]
            chi = math.acosh(e**2/(2*m**2)-1)
            soft = GS**2/(3*math.pi**2)*(chi/math.tanh(chi)-1)
            for r,(b,v,w,p,d) in points.items():
                if not (b>0 and d==0 and all(map(math.isfinite,(b,v,w,p)))):
                    raise ValueError('Unphysical input or double pole')
                if r==1.:
                    for name,value in [('born',b-b0),('os_finite',v-v0),('os_pole',p-p0)]:
                        errors[name] = max(errors[name],abs(value)/b0)
                errors['soft'] = max(errors['soft'],abs(p/b-soft))
                # At fixed masses B(r)/r^2 is a quadratic. Differentiate
                # its interpolant without choosing a common Yukawa power.
                a,z = [t for t in points if t!=r]
                derivative = ((points[a][0]/a**2-b/r**2)*(r-z)/((a-r)*(a-z))
                              +(points[z][0]/z**2-b/r**2)*(r-a)/((z-r)*(z-a)))
                shift = delta*(2*b+r**3*derivative)
                errors['ct'] = max(errors['ct'],abs(w-v-shift)/b)
                if process=='Ah':
                    errors['single'] = max(errors['single'],abs(w-v-2*delta*b)/b)
    for name,value in errors.items():
        print(f'{name}   {value:.5g}',file=sys.stderr)
    if max(errors.values())>5.e-11:
        raise ValueError('Validation mismatch')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--collect',type=Path,help='assemble a new CSV on stdout from the eight runs')
    args = parser.parse_args()
    data = combine(args.collect) if args.collect else records(HERE/'madloop.csv')
    check(data)
    if args.collect:
        writer = csv.writer(sys.stdout,lineterminator='\n')
        writer.writerow(HEADER)
        for key in sorted(data):
            writer.writerow((*key,*data[key]))
