#!/usr/bin/env python3
"""Independent MadLoop electroweak interference for elastic charged leptons."""
import argparse
from contextlib import ExitStack
import csv
from functools import lru_cache
from itertools import product
from math import fsum, isfinite, log
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'charged-pair-full-madloop'))
from currents import (weak, mp, shifts, GRID, physical, decays, scan, soft,
                      constants, BEAMS)

NAME = 'elastic'


def generate(mg,ufo):
    decays.prepare(mg.resolve(),ufo.resolve())
    physical.pair.generate(NAME,['import model FullDecays-full',
        'generate e- e+ > e- e+ QED=2 QCD=0 [virt=QED]'])


def compile_probe(name):
    counts = '8 Born, 770(+6) loops, 158 R2, 0 UV'
    if 'Contributing diagrams generated: '+counts not in Path(name+'.log').read_text():
        raise ValueError('Unexpected MadLoop content in '+name)
    folder, = Path(name,'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if ('Process: e- e+ > e- e+ ' not in source
            or not re.search(r'DATA IDEN/\s*4/',source)
            or not re.search(r'NCOMB\s*=\s*16\b',source)):
        raise ValueError('Unexpected process or spin count in '+name)
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver = (HERE.parent/'pair-gluon-madloop/pairs.f').read_text().replace('@PREFIX@',prefix)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd,target in ((Path(name,'Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,
                           stderr=subprocess.STDOUT)
    decays.neutral.vacuum.phase_probe(name,folder)
    decays.link_shell(name,folder)
    return folder


def spinor(h,antiparticle,c,s,big,small):
    """Left and right two-spinors in the common scattering plane."""
    basis = (c,s) if h>0 else (-s,c)
    if antiparticle:
        factors = (big,-small) if h>0 else (small,-big)
    else:
        factors = (small,big) if h>0 else (big,small)
    return tuple(tuple(f*x for x in basis) for f in factors)


def dot(a,b):
    # All spinors in this plane are real.
    return a[0]*b[0]+a[1]*b[1]


def scalar(a,b,sign):
    return dot(a[0],b[1])+sign*dot(a[1],b[0])


@lru_cache(None)
def variation(beam,energy,cosine,spin):
    """Differentiate the direct and exchange trees at fixed external states."""
    s,c = mp.mpf(energy)**2,mp.mpf(cosine)
    m,_,Q,T = weak.fermions[beam]
    t = -(s-4*m*m)*(1-c)/2
    E = mp.mpf(energy)/2
    big = mp.sqrt(E+mp.sqrt(E**2-m*m))
    small = m/big
    C,S = mp.sqrt((1+c)/2),mp.sqrt((1-c)/2)
    u1,v2,u3,v4 = [spinor(h,i%2,*( (1,0) if i<2 else (C,S) ),big,small)
                   for i,h in enumerate(spin)]
    dE,ds2,dZ,dH,dT,dv,prefactor = constants()
    dm,L,R = shifts.field_shifts(beam,'EW')
    fields = (L,R)
    z = (T-Q*weak.sw**2,-Q*weak.sw**2)
    common = 2*(dm-dv)+L+R
    born,change = 0,shifts.Terms()
    for sign,k,a,b,x,y in [(1,s,v2,u1,u3,v4),(-1,t,u3,u1,v2,v4)]:
        for i,j in product((0,1),repeat=2):
            pair = dot(a[i],y[j])*dot(x[j],b[i])
            if i==j:
                pair = dot(a[i],b[i])*dot(x[j],y[j])-pair
            J = 2*sign*pair
            photon = J*(Q*weak.e)**2/k
            neutral = J*z[i]*z[j]*(weak.e/(weak.sw*weak.cw))**2/(k-weak.z)
            born += photon+neutral
            legs = fields[i]+fields[j]
            change += photon*(2*dE+legs)
            change += neutral*(prefactor+legs+dZ/(k-weak.z)-Q*(1/z[i]+1/z[j])*ds2)
        yukawa = sign*(m/weak.vev)**2
        chi = yukawa*scalar(a,b,-1)*scalar(x,y,-1)/(k-weak.z)
        higgs = -yukawa*scalar(a,b,1)*scalar(x,y,1)/(k-weak.h)
        born += chi+higgs
        change += chi*(common+(dZ-dT)/(k-weak.z))
        change += higgs*(common+dH/(k-weak.h))
    return float(born*born),2*born*change


def combine(name,folder,beam,field,scale,variant):
    probes = [scan(name,folder,beam,field,scale,phase,variant) for phase in (False,True)]
    tables = {}
    for point in GRID:
        re,im = (data[point] for data in probes)
        pole = soft(beam,field,*point)
        out = tables[point] = {}
        for spin in sorted(re):
            if not spin:
                continue
            B,P,V,D = re[spin]
            BI,PI,VI,DI = im[spin]
            if B!=BI or D or DI:
                raise ValueError('Check Born projection and double pole')
            tree,shift = variation(beam,*point,spin)
            p,v = shifts.as_floats(shift,scale)
            values = B,P+p,PI,V+v,VI,P,V,VI,p,v
            norm = re[()][0]
            if abs(B-tree)>1.e-11*norm or not all(map(isfinite,values)):
                raise ValueError('Born mismatch or non-finite virtual '+str((beam,field,scale,point,spin)))
            # Classify the unmodified scalar invariants separately. In some
            # runs shell roundoff changes a soft integral into a finite one.
            err = abs(complex(values[1],PI)-B*pole)/norm
            if variant=='shell' and err>1.e-11:
                raise ValueError('Pole mismatch '+str((beam,field,scale,point,spin,err)))
            out[spin] = values
        out[()] = tuple(fsum(column)/4 for column in zip(*out.values()))
    return tables


def run(args):
    if not (args.reuse or args.replay):
        generate(args.mg,args.ufo)
    fixed = 'h1 h2 h3 h4 '
    key = 'beam field energy cosine mu '
    result = 'born ir_re ir_im re im'
    files = ['averaged','helicity','native-averaged','native-helicity','subtractions']
    with ExitStack() as stack:
        writers = {}
        for name in files:
            out = csv.writer(stack.enter_context(open(name+'.csv','w')),lineterminator='\n')
            header = key+(fixed if 'averaged' not in name else '')
            if name=='subtractions':
                header += 'bare_pole bare_re bare_im ct_pole ct_re'
            else:
                header += result
            out.writerow(header.split())
            writers[name] = out
        worst = {k:0. for k in ('scale','native')}
        diagnostic = csv.writer(stack.enter_context(open('pole-checks.csv','w')),lineterminator='\n')
        diagnostic.writerow((key+'shell_error native_error native_status').split())
        physical_count = native_failures = 0
        for name in (NAME,):
            if args.replay:
                folder = None
            elif args.reuse:
                folder, = Path(name,'SubProcesses').glob('P*_*')
            else:
                folder = compile_probe(name)
            for beam in BEAMS:
                field = beam
                base = {}
                for scale in (1,2):
                    mu = physical.inputs()['MU_R']*scale
                    shell = combine(name,folder,beam,field,scale,'shell')
                    native = combine(name,folder,beam,field,scale,'native')
                    for point,table in shell.items():
                        norm = table[()][0]
                        prediction = soft(beam,field,*point)
                        def residual(rows):
                            return max(abs(complex(p,q)-prediction*b) for b,p,q,*_ in rows.values())/norm
                        primary,unmatched = residual(table),residual(native[point])
                        if primary>1.e-11:
                            raise ArithmeticError('Unexpected massive pole')
                        failed = unmatched>1.e-11
                        native_failures += failed
                        diagnostic.writerow([beam,field,*point,mu,primary,unmatched,'FAIL' if failed else 'PASS'])
                        for h,row in table.items():
                            values = row[:5]
                            raw = native[point][h][:5]
                            if scale==1:
                                base[point,h] = values
                            else:
                                b,p,q,r,s = base[point,h]
                                expected = (b,p,q,r+p*log(4),s+q*log(4))
                                worst['scale'] = max(worst['scale'],max(
                                    abs(a-b) for a,b in zip(values,expected))/norm)
                            worst['native'] = max(worst['native'],max(
                                abs(a-b) for a,b in zip(values,raw))/norm)
                            stem = 'helicity' if h else 'averaged'
                            head = [beam,field,*point,mu,*h]
                            writers[stem].writerow(head+list(values))
                            writers['native-'+stem].writerow(head+list(raw))
                            if h:
                                physical_count += 1
                                writers['subtractions'].writerow(head+list(row[5:]))
                print(beam,field,worst,flush=True)
        print('Native scalar-input soft-pole failures',native_failures,'of',physical_count//16)
        if physical_count!=192 or worst['scale']>1.e-10:
            raise ValueError('Incomplete coverage or inconsistent scale dependence')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reuse',action='store_true',help='reuse compiled probes')
    group.add_argument('--replay',action='store_true',help='recover from saved logs')
    run(parser.parse_args())
