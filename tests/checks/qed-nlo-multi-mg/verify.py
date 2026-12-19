"""Check each independent, spin-averaged MG weight against QED soft limits."""
import argparse
import ctypes as c
from itertools import combinations
from math import acosh, sqrt, tanh, pi, isfinite
from pathlib import Path
import random
import subprocess
import sys
from time import process_time
from setup import channels, token

ALPHA = 1/137.035999084


def dot(a, b):
    return a[0]*b[0] - sum(x*y for x,y in zip(a[1:],b[1:]))


def point(legs, seed, photon_energy=0.):
    """An interior point in each channel, with optional final soft photon."""
    masses = [int(l != 'a') for l in legs]
    energy = 1. if not sum(masses) else max(2,sum(masses[2:]))+.5
    e = (energy**2 + masses[0] - masses[1])/(2*energy)
    beam = sqrt(e**2 - masses[0])
    p = [[e,0.,0.,beam], [energy-e,0.,0.,-beam]]
    gen = random.Random(seed)
    v = [[gen.uniform(-1,1) for _ in range(3)] for _ in legs[3:]]
    v.append([-sum(c) for c in zip(*v)])
    # The hard final state recoils against k=(w,3w/5,0,4w/5).
    w = photon_energy
    M = sqrt(energy**2-2*energy*w)
    k = [w,.6*w,0.,.8*w]
    lo,hi = 0., 64.
    for _ in range(70):
        x = (lo+hi)*.5
        energies = [sqrt(m+x*x*sum(t*t for t in b)) for m,b in zip(masses[2:],v)]
        if sum(energies)<M: lo = x
        else: hi = x
    for b,ei in zip(v,energies):
        a = -x*sum(t*y for t,y in zip(b,k[1:]))
        p.append([((energy-w)*ei+a)/M] +
                 [x*t-y*(ei+a/(energy-w+M))/M for t,y in zip(b,k[1:])])
    if w:
        p.append(k)
        masses.append(0)
    if max(abs(dot(a,a)-m) for a,m in zip(p,masses))>1e-12 or \
       max(abs(row[0]+row[1]-sum(row[2:])) for row in zip(*p))>1e-12:
        raise ArithmeticError('kinematics failed')
    return p


def evaluate(lib,name,ps):
    nums = [v for row in ps for v in row]
    vals = (c.c_double*4)()
    status = getattr(lib,'mg_'+name)((c.c_double*len(nums))(*nums),vals)
    if status or not all(map(isfinite,vals)):
        raise ValueError((name,status,list(vals)))
    return vals


def verify(legs, seed, directory, energy, helicities):
    lib=c.CDLL(str(Path(directory,token(legs)+'.so').resolve()))
    if lib.mg_init():
        raise RuntimeError('MadGraph initialization failed')
    p=point(legs,seed)
    if legs=='aaaaaa':
        p=[[energy*x for x in row] for row in p]
    start=process_time()
    b,v,pole,double=evaluate(lib,'virtual',p)
    elapsed=process_time()-start
    if legs=='aaaaaa':
        if not (v>0 and abs(b)+abs(pole)+abs(double)<1e-8*v):
            raise ArithmeticError((b,v,pole,double))
        if helicities:
            nums=[x for row in p for x in row]
            ps=(c.c_double*len(nums))(*nums)
            weights=[]
            for h in range(64):
                vals=(c.c_double*4)()
                status=lib.mg_hel(ps,h,vals)
                if status or not isfinite(vals[1]) or vals[1]<0:
                    raise ArithmeticError((h,status,list(vals)))
                weights.append(vals[1])
            if abs(sum(weights)/64-v)>1e-8*v:
                raise ArithmeticError(('helicity average',sum(weights)/64,v))
        print('PASS',legs,'energy',energy,'loop square',v,'status',lib.mg_status(),
              'seconds',elapsed,'checked helicities',64 if helicities else 0,flush=True)
        return
    # The one-loop massive QED interference contains only a single soft pole.
    charge=[(-1 if i<2 else 1)*{'e':-1,'E':1,'a':0}[l] for i,l in enumerate(legs)]
    idx=[i for i,q in enumerate(charge) if q]
    if sum(charge) or b<=0:
        raise ValueError(legs)
    infrared=0.
    for i,j in combinations(idx,2):
        chi=acosh(dot(p[i],p[j]))
        infrared-=charge[i]*charge[j]*(chi/tanh(chi)-1)
    expected=ALPHA/pi*infrared*b
    b_tree=evaluate(lib,'born',p)[0]
    # Independent check of the normalization and ordering of the real-emission library.
    pr=point(legs,seed,1e-7)
    k=pr[-1]
    current=[sum(charge[i]*p[i][j]/dot(p[i],k) for i in idx) for j in range(4)]
    eikonal=-4*pi*ALPHA*dot(current,current)*b_tree
    exact=evaluate(lib,'real',pr)[0]
    errors=(abs(b_tree/b-1),abs(pole/expected-1),abs(double/b),abs(exact/eikonal-1))
    # Small poles may have large relative errors even when the absolute
    # mismatch is tiny. Also report the unscaled relative discrepancy.
    if abs(pole-expected)>=1e-7*max(b,abs(v)) or \
       errors[0]>1e-8 or errors[2]>1e-8 or errors[3]>1e-4:
        raise ArithmeticError((legs,seed,b,v,pole,double,expected,errors))
    print('PASS',legs,'virtual',b,v,pole,double,'status',lib.mg_status(),'seconds',elapsed,
          'relative_born_pole_double_over_born_soft',*errors,flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('labels',nargs='*')
    a.add_argument('--directory',default='lib')
    a.add_argument('--seed',type=int,default=1001)
    a.add_argument('--photon-energy',type=float,default=1.,help='CM energy for the six-photon check')
    a.add_argument('--check-helicities',action='store_true',help='also check the six-photon helicity average')
    a.add_argument('--worker',action='store_true')
    args=a.parse_args()
    if args.worker:
        verify(args.labels[0],args.seed,args.directory,args.photon_energy,args.check_helicities)
    else:
        for label in args.labels or channels:
            cmd=[sys.executable,'-B',__file__,label,'--worker','--seed',str(args.seed),
                 '--directory',args.directory,'--photon-energy',str(args.photon_energy)]
            if args.check_helicities:
                cmd.append('--check-helicities')
            res=subprocess.run(cmd,capture_output=True,text=True)
            row=[line for line in res.stdout.splitlines() if line.startswith('PASS '+label+' ')]
            if res.returncode or len(row)!=1:
                raise RuntimeError((label,res.stdout[-1000:],res.stderr[-300:]))
            print(row[0],flush=True)
