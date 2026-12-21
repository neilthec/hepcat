#!/usr/bin/env python3
"""Feynman projection for neutrino beams with a gluon on the outgoing pair."""
import argparse
import csv
from itertools import product
from math import acosh, pi, sqrt
from pathlib import Path
import sys
import numpy as np

sys.dont_write_bytecode = True
from pair import photons, ref, v, here


def generate(library,output):
    source = (here.parents[2]/'models/vars1.mdl').read_text()
    p = {k.strip():float(x) for k,x,*_ in
         (row.split('|') for row in source.splitlines()[3:] if '|' in row)}
    ref.e,ref.sw,mw = p['EE'],p['SW'],p['MW']
    ref.cw = sqrt(1-ref.sw**2)
    mz,ref.vev = mw/ref.cw,2*ref.sw*mw/ref.e
    v.mass = dict(A=0.,Z=mz,chi=mz,h=p['Mh'])
    tensor = photons.library(library,mz*mz)
    strength = 4*p['GG']**2/3
    initial = (0.,0.,.5)
    rows,checks = [],[]
    for beam,q,(energy,z) in product(('ne','nm','nl'),'udcsbt',((500,.4),(800,-.27))):
        mass = p['Mtp' if q=='t' else 'M'+q]
        final = (mass,2/3,.5) if q in 'uct' else (mass,-1/3,-.5)
        trees = photons.exchange(initial,final,energy,z)
        if trees[1].any():
            raise ValueError('Unexpected scalar exchange')
        born = trees.sum(axis=0)
        virtual = photons.vertex(tensor,initial,final,energy,z,1,trees)
        uv,ir,finite = virtual*(strength/(ref.e*final[1])**2)
        x = energy**2/(2*mass**2)-1
        pole = strength/(8*pi**2)*((acosh(x)-1j*pi)/sqrt(1-1/x**2)-1)
        scale = np.linalg.norm(born)
        if not scale or not np.isfinite(finite).all():
            raise ArithmeticError('Invalid neutrino input')
        off = max(max(abs(row[1]).max(),abs(row[:,0]).max())
                  for row in (born,uv,ir,finite))
        checks.append((abs(uv).max()/scale,abs(ir-pole*born).max()/scale,off/scale))
        for j,k in product(range(2),repeat=2):
            spin = (0,1,j,k)
            rows.append((beam,q,energy,z,mz,-1,1,2*j-1,2*k-1,born[spin],
                         ir[spin].real,ir[spin].imag,finite[spin].real,finite[spin].imag))
    errors = np.max(checks,axis=0)
    print(len(rows),'spins. UV, soft and inactive-helicity residuals / Born norm',*errors)
    if len(rows)!=144 or not np.isfinite(errors).all() or np.max(errors)>1.e-12:
        raise ArithmeticError('Incomplete neutrino reference')
    with output.open('w') as stream:
        out = csv.writer(stream,lineterminator='\n')
        out.writerow('beam field energy cosine mu h1 h2 h3 h4 born ir_re ir_im re im'.split())
        out.writerows(rows)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('library',type=Path)
    parser.add_argument('table',type=Path)
    args = parser.parse_args()
    generate(args.library,args.table)
