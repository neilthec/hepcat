"""Independent MadLoop spin sums, helicity-resolved interferences and pole checks."""
import argparse
import csv
import ctypes as c
from itertools import combinations
from math import acosh, isfinite, pi, tanh
from pathlib import Path
from time import process_time

from points import acceptance, seeds
from setup import seven, token
from verify import ALPHA, dot, evaluate, point


def pole_ratio(legs,p):
    charges=[(-1 if i < 2 else 1)*{'e':-1,'E':1,'a':0}[t] for i,t in enumerate(legs)]
    if sum(charges):
        raise ValueError('Nonconserving ordering')
    terms=0.
    for i,j in combinations((k for k,q in enumerate(charges) if q),2):
        x=acosh(dot(p[i],p[j]))
        terms-=charges[i]*charges[j]*(x/tanh(x)-1.)
    return ALPHA/pi*terms


def soft_reference(legs,p,born,soft):
    current=[sum((1 if i < 2 else -1)*{'e':1,'E':-1,'a':0}[t]*p[i][j]/dot(p[i],soft)
                 for i,t in enumerate(legs) if t!='a') for j in range(4)]
    return -4*pi*ALPHA*dot(current,current)*born


def load(folder,legs):
    lib=c.CDLL(str((folder/(token(legs)+'.so')).resolve()))
    if lib.mg_init():
        raise RuntimeError('Cannot initialize MadLoop')
    return lib


def tree(lib,legs,seed,p):
    start=process_time()
    born=evaluate(lib,'born',p)[0]
    tb=process_time()-start
    start=process_time()
    real=evaluate(lib,'real',point(legs+'a',seed))[0]
    tr=process_time()-start
    low=point(legs,seed,photon_energy=1e-7)
    soft=evaluate(lib,'real',low)[0]
    expected=soft_reference(legs,p,born,low[-1])
    return born,real,tb,tr,abs(soft/expected-1.)


def virtual(lib,p,h):
    nums=[v for k in p for v in k]
    src=(c.c_double*len(nums))(*nums)
    w=(c.c_double*4)()
    t=process_time()
    rc=lib.mg_virtual(src,w) if h==-1 else lib.mg_fixed(src,h,w)
    return list(w),lib.mg_status(),rc,process_time()-t


HEADER=['process','seed','helicity','roots','accepted','born','finite','single','double',
        'expected_single','tree_born','real','seconds','tree_seconds','real_seconds',
        'soft_relative','status','return_code','check']


def scan(args):
    legs=args.process
    photons=set(legs)=={'a'}
    lib=load(args.directory,legs)
    labels=args.helicities or [-1]
    if any(h < -1 or h >= 128 for h in labels):
        raise ValueError(labels)
    with args.output.open('x',newline='',buffering=1) as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(HEADER)
        for seed in seeds(legs,args.start,args.count,args.accepted_only):
            p=point(legs,seed)
            ratio=pole_ratio(legs,p)
            data=tree(lib,legs,seed,p) if not photons else [None]*5
            bt,real,tb,tr,es=data
            for h in labels:
                (b,v,s,d),status,rc,t=virtual(lib,p,h)
                checks=[]
                if rc or not all(map(isfinite,(b,v,s,d))):
                    checks.append('unstable')
                if photons:
                    # Save the raw numerical residual. No relative error is
                    # meaningful when charge conjugation predicts exact zero.
                    checks.append('odd-photon')
                else:
                    if abs(s-ratio*b)>1e-7*max(abs(b),abs(v)) or abs(d)>1e-8*abs(b):
                        checks.append('pole')
                    if h==-1 and abs(b-bt)>1e-8*bt:
                        checks.append('born')
                    if es>1e-4:
                        checks.append('soft')
                out.writerow([legs,seed,h,p[0][0]+p[1][0],int(acceptance(legs,p)),
                              b,v,s,d,ratio*b,bt,real,t,tb,tr,es,status,rc,
                              '+'.join(checks) if checks else 'pass'])
                print(legs,seed,h,'seconds',t,'status',status,checks,flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('process',choices=seven)
    a.add_argument('output',type=Path)
    a.add_argument('--start',type=int,default=1001)
    a.add_argument('--count',type=int,default=5)
    a.add_argument('--directory',type=Path,default=Path('lib'))
    a.add_argument('--accepted-only',action='store_true')
    a.add_argument('--helicities',nargs='+',type=int)
    args=a.parse_args()
    if args.process=='aaaaaaa' and not args.helicities:
        a.error('Choose explicit helicities for the seven-photon residual check')
    scan(args)
