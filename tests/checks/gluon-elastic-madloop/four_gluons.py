#!/usr/bin/env python3
"""MadLoop gg scattering with six massive quark loops."""
import csv
from itertools import product
from math import fsum,isfinite,pi
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'gluon-quark-madloop'))
from operators import add,dot,triple,GLEG,A,MU,GS,mp,log
from elastic import frame
from scattering import POINTS,arguments
import virtual

SPINS = set(product((-1,1),repeat=4))
BASIS = ((72,36),(36,72))
EXCHANGE = (((-108,-54),(-54,-54)),
            ((-54,-54),(-54,-108)),
            ((-54,0),(0,-54)))
# f(a,b,x) f(c,d,x), f(a,c,x) f(b,d,x), with
# f(a,d,x) f(b,c,x) the difference of the latter and the former.


def inner(x,y,matrix=BASIS):
    return sum(a*b*m for row,a in zip(matrix,x) for b,m in zip(y,row))


def project(p,eps,missing):
    def pair(i,j):
        return dot(eps[i],eps[j])
    def current(i,j):
        return triple(eps[i],eps[j],p[i],p[j])
    tree = []
    rational = []
    invariants = []
    for i,j,k in ((1,2,3),(2,1,3),(3,1,2)):
        q = add(p[0],p[i])
        D = dot(q,q)
        exchange = dot(current(0,i),current(j,k))/D
        four = pair(0,j)*pair(i,k)-pair(0,k)*pair(i,j)
        tree.append(GS**2*(exchange+four))
        rational.append(-2*A*missing*GS**2*exchange/D)
        invariants.append(D)
    def reduced(x):
        return (x[0]-x[2],x[1]+x[2])
    return reduced(tree),reduced(rational),invariants


def controls(energy,c,spin,missing):
    p,states = frame('AAAA',energy,c)
    eps = [state[h] for state,h in zip(states,spin)]
    tree,rat,inv = project(p,eps,missing)
    ward,_,_ = project(p,[p[0],*eps[1:]],0)
    born = inner(tree,tree)
    double = -24*A*born
    pole = -22*float(born)
    for D,matrix in zip(inv,EXCHANGE):
        L = log(float(MU*MU/abs(D)))+(1j*pi if D>0 else 0)
        pole += 4*float(inner(tree,tree,matrix))*L
    return (float(born),float(double),2*float(A)*pole,float(2*inner(tree,rat)),
            float(inner(ward,ward)/energy**2))


def export(model='FullDecays-full'):
    virtual.physical.pair.generate('four',['import model '+model,
        'generate g g > g g QCD=2 QED=0 [virt=QCD]'])


def compile_probe(counts):
    return virtual.compile_orders('four',counts,'g g','g g',512,16)


def combine(folder):
    cfg = virtual.matching_card('nu','ne')
    expected = [0.]*4+[cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    missing = sum(cfg[virtual.MASS[f]]**2 for f in 'udcs')
    raw = virtual.read_orders('four',folder,Path('four.raw'),cfg,POINTS,expected,SPINS,1,True)
    tables = {}
    for point,rows in raw.items():
        out = {}
        errors = [0.]*4
        for spin,(b,value,pole,double) in rows.items():
            b2,d,p,rational,ward = controls(*point,spin,missing)
            # Undo both initial color averaging and the identical final pair.
            B = b*128
            value,pole,double = (complex(x.real*128,x.imag) for x in (value,pole,double))
            # 2 dg/g + 2 dZ_G at amplitude level, six active flavors.
            dp = float((4*GLEG.uv+7*A)*2*B)
            dv = float(4*GLEG.finite*2*B)
            P,F = pole+dp,value+dv+rational
            tests = [abs(B-b2),abs(double-d),abs(P-p),abs(ward)]
            errors = [max(x,y) for x,y in zip(errors,tests)]
            out[tuple(2*i for i in spin)] = (B,double.real,double.imag,P.real,P.imag,F.real,F.imag,
                                         pole.real,pole.imag,value.real,value.imag,dp,dv,rational)
        avg = [fsum(v)/256 for v in zip(*out.values())]
        tables[point] = out,avg,[x/(64*avg[0]) for x in errors]
    return tables


def run(args):
    if not (args.replay or args.reuse):
        virtual.decays.prepare(args.mg.resolve(),args.ufo.resolve())
        export()
    folder = None if args.replay else compile_probe(COUNTS['four'])
    with (open('averaged.csv','w') as avg,open('helicity.csv','w') as spin,
          open('subtractions.csv','w') as raw,open('checks.csv','w') as control):
        a,h,t,c = (csv.writer(f,lineterminator='\n') for f in (avg,spin,raw,control))
        key = 'energy cosine mu'.split()
        fixed = key+'h1 h2 h3 h4'.split()
        values = 'born ir2_re ir2_im ir_re ir_im re im'.split()
        a.writerow(key+values)
        h.writerow(fixed+values)
        t.writerow(fixed+'bare_pole_re bare_pole_im bare_re bare_im ct_pole ct_re rational'.split())
        c.writerow(key+['tree','double','pole','ward'])
        for (energy,z),(rows,average,status) in combine(folder).items():
            if not all(map(isfinite,average)) or max(status)>1.e-9:
                raise ValueError('Tree or pole test failed '+str((energy,status)))
            k = (energy,z,virtual.physical.inputs()['MZ'])
            a.writerow([*k,*average[:7]])
            c.writerow([*k,*status])
            for slot,row in rows.items():
                h.writerow([*k,*slot,*row[:7]])
                t.writerow([*k,*slot,*row[7:]])
            print(energy,z,'Born, double, single, Ward',*status,flush=True)


COUNTS = {
    'four': '4 Born, 186 loops, 70 R2, 0 UV',
}


if __name__=='__main__':
    run(arguments(__doc__))
