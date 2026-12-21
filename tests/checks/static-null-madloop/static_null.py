#!/usr/bin/env python3
"""Direct static electromagnetic and weak currents from continued MadLoop vertices."""
from pathlib import Path
import argparse
import csv
from itertools import product
import sys

import mpmath as mp

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'threshold-madloop'))
import threshold as th
ml = th.ml
bp = ml.bp

# Daughters, loops, denominator groups and local rational terms.
catalog = {'aww': ('w- w+',48,31,13), 'aee': ('e- e+',8,4,2),
           'att': ('t t~',22,9,4), 'abb': ('b b~',22,9,4),
           'att_QCD': ('t t~',1,1,1), 'abb_QCD': ('b b~',1,1,1),
           'gtt': ('t t~',10,6,4), 'gbb': ('b b~',10,6,4)}
mass = dict(e='Me',m='MM',l='MTA',**th.quarks)
yukawa = dict(e='yme',m='ymm',l='ymtau',u='ymup',d='ymdo',s='yms',c='ymc',t='ymt',b='ymb')


def run():
    for name in catalog:
        if name=='aww':
            fields = ['']
        elif name=='aee':
            fields = 'eml'
        else:
            fields = 'uct' if name[1]=='t' else 'dsb'
        for field in fields:
            for scale in (1,2):
                yield name,field,scale


def parameters(scale,f):
    p = th.parameters(scale,'')
    if f and f in 'eml':
        pairs = [('e',f)]
    elif f:
        family = next(pair for pair in ('ud','cs','tb') if f in pair)
        pairs = zip('tb',family)
    else:
        return p
    for i,j in pairs:
        for names in (mass,yukawa):
            a,b = names[i],names[j]
            p[a],p[b] = p[b],p[a]
    return p


def waves(name,p):
    if name!='aww':
        m = p[{'e':'Me','b':'MB','t':'MT'}[name[1]]]
        yield from th.waves('gtt_QCD',dict(MT=m))
        return
    # Continued W pair with the incoming W- at rest.
    m = mp.mpf(p['MW'])
    v = mp.matrix([1,mp.j,0])/2
    momentum = [(0,*(-m*v)),(m,*(m*v)),(-m,0,0,0)]
    for h,e in zip('tzk',[(1,0,0,0),(0,0,0,1),(0,*v)]):
        for i,j in product(range(3),repeat=2):
            x = (v[i],*(mp.eye(3)[:,i]+v[i]*v/2))
            y = (0,*mp.eye(3)[:,j])
            yield h+'xyz'[i]+'xyz'[j],momentum,[e,x,y],1


def build(name):
    norm = 4 if name[0]=='g' else 1 if name in ('aee','aww') else 3
    return th.build(name,catalog,norm)


def scan():
    directories = {name:build(name) for name in catalog}
    for name,f,scale in run():
        th.scan(name,directories[name],scale,f,parameters,waves)

def quadratic(a,b,s,mu):
    """Moments of D^-1 and log(mu²/D) at real W or charged-fermion poles."""
    s = mp.re(s)
    if s==0:
        return th.line(a,b,s,mu)
    if not a*b and abs(s-a-b)<mp.mpf("1e-24"):
        # At the ends of a massless bubble only the logarithm is used.
        return th.soft(a,b,s,mu)[:2]
    d = (s+a-b)**2-4*s*a
    if d==0:
        raise ValueError("Degenerate massive pair")
    roots = [(s+a-b+h*mp.sqrt(d))/(2*s) for h in (-1,1)]
    limits = [mp.mpf(0),mp.mpf(1)]
    poles,logs = [],[]
    for i,t in enumerate(roots):
        if abs(t)<mp.mpf("1e-60"):
            t = mp.mpf(0)
        if abs(t-1)<mp.mpf("1e-60"):
            t = mp.mpf(1)
        if t==0 or t==1:
            # J at the endpoint is needed only in integrands containing
            # a factor 1-y. The common endpoint logarithm cancels.
            l = 0
        elif mp.im(t)!=0:
            l = mp.log(1-t)-mp.log(-t)
        else:
            l = mp.log(abs((1-t)/t))
            if 0<t<1:
                l += (2*i-1)*mp.j*mp.pi
                limits.append(t)
        L = [l]
        for j in range(1,7):
            L.append(mp.mpf(1)/j+t*L[-1])
        poles.append(L)
        logs.append([mp.re(x)-(mp.log(abs(1-t)) if t!=1 else 0) for x in L[1:]])
    limits.sort()
    J = [(x-y)/mp.sqrt(d) for x,y in zip(poles[1],poles[0])]
    K = []
    for j in range(1,6):
        val = mp.log(mu**2/s)+sum(v[j-1] for v in logs)
        for left,right in zip(limits,limits[1:]):
            x = (left+right)/2
            if (1-x)*a+x*b-x*(1-x)*s<0:
                val += mp.j*mp.pi*(right**j-left**j)
        K.append(val/j)
    return J,K


def tensor(n,degree,p,mass2,mu):
    return th.tensor(n,degree,p,mass2,mu,quadratic)


def data(name,f,scale):
    return th.read(name,scale,f,parameters,waves,catalog,tensor)


def coefficients(t,scale):
    return t.uv,t.ir,t.finite+(t.uv+t.ir)*mp.log(scale**2)


def rational(name,f,scale,rows):
    with Path(f'{name}{f}-{scale}.raw').open() as stream:
        entries = [th.triples(line.split()[1:]) for line in stream if line.startswith('LOCAL')]
    if len(entries)!=len(rows) or any(len(v)!=catalog[name][-1] for v in entries):
        raise ValueError("Incomplete local terms")
    for v,parts in zip(rows.values(),entries):
        th.check(sum(parts),v[4])
    return dict(zip(rows,entries))


def w_records(scale,rows,local):
    m = bp.weak.mw
    _,_,_,_,_,_,wave,mix,g,dg,*_ = bp.parameters()
    total = dg['A']+wave['A']+2*wave['W']+mix['A']*(g['Z']/g['A'])
    fermions = 2*wave['W']-bp.weak.linear.counterterms()['dZ_WW']
    for sector,c in [('bosons',total-fermions),('fermions',fermions),('full',total)]:
        u,i,v = coefficients(c,scale)
        values = {}
        for key,(B,U,I,V,R,_,_,groups) in rows.items():
            if sector!='full':
                # Genuinely separate boson and fermion pieces, each with
                # their own local and pole terms.
                boson = sector=='bosons'
                U,I,V = map(sum,zip(*(groups[:10] if boson else groups[10:])))
                R = local[key][0] if boson else sum(local[key][1:])
                V += R
            th.check((U+B*u)/m)
            th.check((I+B*i)/m)
            values[key] = V+B*v
            if key.startswith('k'):
                th.check(B)
                th.check(V)
            yield [sector,parameters(scale,'')['MU_R'],key,
                   *th.parts(B,U,I,V,R,B*u,B*i,B*v,V+B*v)]
        th.check(values['zxz'],-values['zzx'])
        # Two independent nonzero projections of the quadrupole tensor.
        th.check(values['txx']-values['tzz'],-mp.j*values['txy'])
        th.check(values['tyy']-values['tzz'],mp.j*values['tyx'])


def shifts(name,f,scale):
    sector = 'QCD' if name.endswith('_QCD') else 'EW'
    _,left,right = bp.shifts.field_shifts(f,sector)
    transfer = bp.Terms()
    if sector=='EW':
        _,_,q,t = bp.weak.fermions[f]
        _,a,b = bp.weak.external(f,'F')
        _,x,y = bp.weak.external(f,'U')
        transfer = (a+b-x-y)/2
        if name[0]=='a':
            mix = bp.parameters()[7]['A']*(t/(q*bp.S*bp.C))
            left += mix
            transfer += mix/2
        # Separately check the absorptive chiral residue before the real
        # part projection. Only the top has an open cut.
        left += bp.Terms(0,0,mp.j*mp.im(a.finite))
        right += bp.Terms(0,0,mp.j*mp.im(b.finite))
    return (coefficients((left+right)/2,scale),
            coefficients((left-right)/2,scale),
            coefficients(transfer,scale))


def f_record(name,f,scale,rows):
    sector = 'qcd' if name.endswith('_QCD') else 'ew'
    m,_,q,_ = bp.weak.fermions[f]
    g = bp.E*q if name[0]=='a' else mp.mpf(ml.pairs.GS)
    electric = rows['static',0,0,0]
    magnetic = rows['static',1,0,1]
    B = electric[0]
    th.check(B/(2*m*g),1)
    th.check(magnetic[0]/B,1)
    common,odd,transfer = shifts(name,f,scale)
    # Each spin slot is checked before taking differences. With scaled
    # external spinors the charge and axial matrices on the three axes
    # have support on these entries only.
    for (_,axis,i,j),entry in rows.items():
        even_weight = int(axis==0 and i==j)+int(axis==1 and (i,j)==(0,1))
        odd_weight = ((1-2*i) if axis==1 and i==j else
                      2 if axis==2 and (i,j)==(0,1) else 0)
        th.check(entry[0]/B,even_weight)
        for k,(mean,diff) in enumerate(zip(common,odd),1):
            residual = entry[k]/B+even_weight*mean+odd_weight*diff
            if k!=3 or not (axis==1 and (i,j)==(0,1)):
                th.check(residual)
    values = [(y[-1]-x[-1])/B for x,y in zip(electric[-1],magnetic[-1])]
    th.check((magnetic[4]-electric[4])/B)
    F2 = (magnetic[3]-electric[3])/B
    th.check(F2,sum(values))
    if sector=='qcd':
        A,Z,H,Wv,Wf,G = 0,0,0,0,0,F2
    else:
        A,Z,H = values[:3]
        G = 0
        if name=='aee':
            Wv,Wf = values[3],0
        elif name[0]=='g':
            Wv,Wf = 0,sum(values[3:])
        else:
            Wv,Wf = sum(values[3:6]),sum(values[6:])
        # Only the diagonal partner survives in each CKM sum.
        if name!='aee':
            for j in range(3,len(values),3):
                th.check(values[j])
                th.check(values[j+1])
    U,I,V,R = (x/B for x in electric[1:5])
    du,di,dv = transfer
    th.check(di)
    th.check(mp.im(U))
    th.check(mp.im(I))
    th.check(mp.im(R))
    th.check(mp.im(du))
    th.check(mp.im(common[2]),-mp.im(V))
    th.check(mp.im(odd[2]),-mp.im(rows['static',1,0,0][3]/B))
    return [name[0].upper(),f,sector,parameters(scale,f)['MU_R'],
            *[th.fmt(mp.re(x)) for x in (U,I,R,du,odd[2])],
            *th.parts(V,dv,rows['static',1,0,0][3]/B,A,Z,H,Wv,Wf,G,F2)]


def export():
    w,fermions = [],[]
    for name,f,scale in run():
        rows = data(name,f,scale)
        local = rational(name,f,scale,rows)
        if name=='aww':
            w.extend(w_records(scale,rows,local))
        else:
            fermions.append(f_record(name,f,scale,rows))
        if scale==2:
            for key,(B,U,I,V,R,*_) in rows.items():
                b,u,i,v,r,*_ = previous[key]
                for x,y in zip((B,U,I,V,R),(b,u,i,v+(u+i)*mp.log(4),r)):
                    th.check(x,y)
        previous = rows
    for name,start,other,records in (
            ('vector','sector mu spin','born uv ir finite r2 du di dv total',w),
            ('fermions','current field sector mu uv ir r2 convert_uv odd_ct',
             'finite convert odd photon z h w_vector w_partner gluon f2',fermions)):
        print(name,len(records))
        with Path(name+'.csv').open('w') as stream:
            writer = csv.writer(stream,lineterminator='\n')
            writer.writerow(start.split()+[s+'_'+x for s in other.split() for x in ('re','im')])
            writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse',action='store_true')
    mode.add_argument('--replay',action='store_true')
    args = parser.parse_args()
    mp.mp.dps = 100
    if not (args.reuse or args.replay):
        ml.pairs.decays.prepare(args.mg.resolve(),args.ufo.resolve())
        for name,(daughters,*_) in catalog.items():
            ml.pairs.decays.export(name,name[0]+' > '+daughters)
    if not args.replay:
        scan()
    export()


if __name__=='__main__':
    main()
