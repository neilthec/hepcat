#!/usr/bin/env python3
"""Independent massive ZZ elastic and double-Higgs tests in MadLoop."""
import csv
from functools import lru_cache
from itertools import product
from math import fsum,isfinite
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'neutrino-boson-madloop'))
import virtual
from scattering import POINTS,arguments,SPINS,inputs
from pair_terms import Z,H,V,varied_inputs,mp,ZERO,contract

STATES = {**SPINS,'W':(-1,0,1)}
SLOTS = ('ZZZZ','ZZhh')


def names(label):
    return 'w+ w-' if label=='WW' else ' '.join(label).lower()


def symmetry(name):
    return 2 if name[2:] in ('ZZ','hh') else 1


def spins(name):
    return set(product(*(STATES[x] for x in name)))


def initial(name):
    return len(STATES[name[0]])*len(STATES[name[1]])


def export(name,model='FullDecays-full'):
    process = names(name[:2])+' > '+names(name[2:])
    virtual.physical.pair.generate(name,['import model '+model,
        f'generate {process} QED=2 QCD=0 [virt=QED]'])
    print('Generated',name,flush=True)


def compile_probe(name,counts):
    return virtual.compile_orders(name,counts,names(name[:2]),names(name[2:]),
                                  initial(name)*symmetry(name),len(spins(name)))


def read(name,folder):
    cfg = virtual.matching_card('nu','ne')
    mass = dict(A=0.,Z=cfg['MZ'],h=cfg['MH'],W=cfg['MW'])
    expected = [*(mass[k] for k in name),cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    return virtual.read_orders(name,folder,Path(name+'.raw'),cfg,POINTS,expected,spins(name),1)


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def minus(a):
    return tuple(-x for x in a)


@lru_cache(None)
def frame(name,energy,cosine):
    E,c = mp.mpf(energy),mp.mpf(cosine)
    r = mp.sqrt(1-c*c)
    m = dict(A=0,Z=mp.sqrt(Z),h=mp.sqrt(H),W=virtual.weak.mw)
    a,b,d,f = (m[k] for k in name)
    e1 = (E**2+a*a-b*b)/(2*E)
    e3 = (E**2+d*d-f*f)/(2*E)
    k = mp.sqrt(e1**2-a*a)
    q = mp.sqrt(e3**2-d*d)
    momenta = ((e1,0,0,k),(E-e1,0,0,-k),(-e3,-q*r,0,-q*c),(e3-E,q*r,0,q*c))
    def pol(i,h):
        # Store Im(y) as a real number, with all momenta incoming.
        if h:
            x,z = (1,0) if i<2 else (c,-r)
            return (0,-h*x/mp.sqrt(2),(-1,1,1,-1)[i]/mp.sqrt(2),-h*z/mp.sqrt(2))
        if name[i]=='h':
            return (0,0,0,0)
        K = k if i<2 else q
        p,x,y,z = momenta[i]
        M = m[name[i]]
        return (K/M,p*x/(K*M),0,p*z/(K*M))
    return momenta,[{h:pol(i,h) for h in STATES[q]} for i,q in enumerate(name)]


def correction(name,energy,cosine,spin):
    dz,dh,dt,dv,dg,base,extra,wh,za = varied_inputs('ew')
    wz = base-dg
    p,options = frame(name,energy,cosine)
    a = [opts[h] for opts,h in zip(options,spin)]
    dot = contract
    born,variation = 0,ZERO
    if name=='ZZZZ':
        for i,j,k in ((1,2,3),(2,1,3),(3,1,2)):
            r = add(p[0],p[i])
            den = dot(r,r)-H
            b = -4*Z**2/V**2*dot(a[0],a[i])*dot(a[j],a[k])/den
            born += b
            variation += b*(2*(dz/Z-dv)+4*wz+dh/den)
    elif sorted(name)==list('ZZhh'):
        first,second = [i for i,t in enumerate(name) if t=='Z']
        wave = 2*(wz+wh)
        e = dot(a[first],a[second])
        born = 2*Z/V**2*e
        variation = born*(dz/Z-2*dv+wave)
        pair = add(p[first],p[second])
        den = dot(pair,pair)-H
        b = born*3*H/den
        born += b
        variation += b*(dz/Z-2*dv+wave+(dh+dt)/H+dh/den)
        for i,t in enumerate(name):
            if t!='h':
                continue
            r = add(p[first],p[i])
            den = dot(r,r)-Z
            vector = 4*Z**2/V**2*e/den
            scalar = -4*Z/V**2*dot(a[first],r)*dot(a[second],r)/den
            born += vector+scalar
            variation += vector*(2*(dz/Z-dv)+wave+dz/den)
            variation += scalar*(2*dg+wave+(dz-dt)/den)
    else:
        raise ValueError(name)
    return born,variation


def combine(name,folder,tree=correction,soft=lambda *x:0):
    raw = read(name,folder)
    tables = {}
    for point,rows in raw.items():
        out = {}
        born_error = pole_error = 0.
        for spin,(B,value,pole,double) in rows.items():
            b,d = tree(name,*point,spin)
            B *= symmetry(name)
            # MadLoop divides fixed spins by the final-state symmetry.
            # The phase probe is upstream of this division.
            value = complex(value.real*symmetry(name),value.imag)
            pole = complex(pole.real*symmetry(name),pole.imag)
            born_error = max(born_error,abs(B-float(b*b)))
            ct = d*(2*b)
            dp,dv = complex(ct.uv+ct.ir),complex(ct.finite)
            P,F = pole+dp,value+dv
            pole_error = max(pole_error,abs(P-B*soft(name,*point)))
            out[tuple(2*i for i in spin)] = (B,P.real,P.imag,F.real,F.imag,
                        pole.real,pole.imag,value.real,value.imag,dp.real,dv.real,dv.imag)
        avg = [fsum(v)/initial(name) for v in zip(*out.values())]
        control = born_error/avg[0],pole_error/avg[0]
        tables[point] = out,avg,control
    return tables


def run(args,slots,counts,tree=correction,soft=lambda *x:0):
    if not (args.replay or args.reuse):
        virtual.decays.prepare(args.mg.resolve(),args.ufo.resolve())
    with (open('averaged.csv','w') as avg,open('helicity.csv','w') as spin,
          open('subtractions.csv','w') as raw,open('checks.csv','w') as control):
        a,h,t,c = (csv.writer(f,lineterminator='\n') for f in (avg,spin,raw,control))
        key = 'process energy cosine mu'.split()
        fixed = key+'h1 h2 h3 h4'.split()
        values = 'born ir_re ir_im re im'.split()
        a.writerow(key+values)
        h.writerow(fixed+values)
        t.writerow(fixed+'bare_pole_re bare_pole_im bare_re bare_im ct_pole ct_re ct_im'.split())
        c.writerow(key+['tree','pole'])
        for name in slots:
            if not (args.replay or args.reuse):
                export(name)
            folder = None if args.replay else compile_probe(name,counts[name])
            for (E,z),(rows,average,status) in combine(name,folder,tree,soft).items():
                if not all(map(isfinite,average)) or max(status)>1.e-8:
                    raise ValueError('Tree or soft test failed '+str((name,E,status)))
                k = (name.replace('WW','W+W-'),E,z,inputs()['MZ'])
                a.writerow([*k,*average[:5]])
                c.writerow([*k,*status])
                for slot,row in rows.items():
                    h.writerow([*k,*slot,*row[:5]])
                    t.writerow([*k,*slot,*row[5:]])
                print(name,E,'Born, pole',*status,flush=True)


COUNTS = dict(ZZZZ='3 Born, 666(+15) loops, 103 R2, 0 UV',
              ZZhh='6 Born, 939(+7) loops, 166 R2, 0 UV')


if __name__=='__main__':
    run(arguments(__doc__),SLOTS,COUNTS)
