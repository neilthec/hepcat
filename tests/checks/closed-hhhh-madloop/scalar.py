#!/usr/bin/env python3
"""Independent MadLoop virtual hh -> hh with massive on-shell shifts."""
import argparse
import csv
from functools import lru_cache
from math import pi, isfinite
from pathlib import Path
import re
import sys
import subprocess

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'pair-gluon-madloop'))
import pairs
import decay_shifts as shifts

physical = pairs.physical
GRID = [(300.,-.3),(500.,.4),(800.,-.27)]


def generate(mg,ufo):
    pairs.decays.prepare(mg.resolve(),ufo.resolve())
    physical.pair.generate('hhhh',['import model FullDecays-full',
                                   'generate h h > h h [virt=QED]'])


def compile_probe():
    log = Path('hhhh.log').read_text()
    if 'Contributing diagrams generated: 4 Born, 750(+21) loops, 100 R2, 0 UV' not in log:
        raise ValueError('Unexpected process contents')
    folder, = Path('hhhh/SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    for match in ('NBORNAMPS=4)','NLOOPS=750, NLOOPGROUPS=159, NCTAMPS=100)',
                  'NCOMB=1)','DATA IDEN/ 2/'):
        if match not in source:
            raise ValueError('Unexpected layout '+match)
    if 'JAMP(1,1) = AMP(1)+AMP(2)+AMP(3)+AMP(4)' not in (folder/'born_matrix.f').read_text():
        raise ValueError('Unexpected Born projection')
    for label in ('Num','Denom'):
        path = folder.parent/'MadLoop5_resources'/f'ML5_0_Color{label}Factors.dat'
        rows = [s.split() for s in path.read_text().splitlines()]
        if len(rows)!=850 or any(len(r)!=4 or len(set(r))!=1 for r in rows):
            raise ValueError('Expected a common color projection')
        if any(r[0]!='1' for r in rows[:100]):
            raise ValueError('Unexpected local color weight')
    path = folder/'CT_interface.f'
    source = path.read_text()
    old = '      RES(1)=NORMALIZATION*2.0D0*DBLE(RES(1))'
    new = '      CALL HHHHSAVE(ID,RES,NORMALIZATION)\n'+old
    if source.count(old)!=1:
        raise ValueError('Expected one CutTools projection')
    if new not in source:
        path.write_text(source.replace(old,new))
    driver = (HERE.parent/'fermion-madloop/hhhh.f').read_text()
    driver = driver.replace('AT(3,40)','AT(3,100)').replace(',63)',',159)').replace('SEEN(63)','SEEN(159)').replace('ID.GT.63','ID.GT.159')
    driver = driver.replace('COMPLEX*16 AB','COMPLEX*32 AB').replace('ML5_0_AMP','ML5_0_MP_AMP')
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path('hhhh.build').open('w') as log:
        for cwd,target in ((Path('hhhh/Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,
                           stderr=subprocess.STDOUT)
    return folder


def scan(folder,scale,mode):
    p = physical.inputs()
    p.update(lamWS=0.,aS=pairs.GS**2/(4*pi))
    p['MU_R'] *= scale
    raw = Path(f'hhhh-{scale}-{mode}.raw')
    points = GRID+[(E,-z) for E,z in GRID]
    if folder:
        pairs.GRID = points
        pairs.generate_log('hhhh',folder,p,mode,False,'native',raw)
    data = raw.read_text()
    if 'is unstable' in data:
        raise ValueError('Unstable reduction in '+str(raw))
    rows = {}
    vals, = [line.split()[1:] for line in data.splitlines() if line.startswith('MASS ')]
    if list(map(float,vals))!=[p['MH'],p['MU_R']]:
        raise ValueError('Unexpected masses or scale')
    for line in data.splitlines():
        if not line.startswith('HH '):
            continue
        values = list(map(float,line.split()[1:]))
        status,E,z,b2,r0,r1,r2,B,Bi,V,Vi,P,Pi,D,Di = values
        if not all(map(isfinite,values)) or status!=120:
            raise ValueError('Bad point '+line)
        if max(map(abs,[Bi,b2-B*B/2,r0-B*V,r1-B*P,r2-B*D,D,Di,Pi]))>1.e-11:
            raise ValueError('Failed common interference '+line)
        rows[E,z] = B,complex(V,Vi),P
    if list(rows)!=points:
        raise ValueError('Incomplete grid')
    return rows


@lru_cache(None)
def constants():
    """Real on-shell model shifts at mu=MZ in the linear Feynman reference."""
    w = shifts.weak
    b = w.Bosons(w.mz,w.mw,w.mh,4*w.mp.pi/w.e**2)
    c = b.counterterms()
    p = physical.inputs()
    ct = shifts.ct
    e,W,Z,H,_ = ct.parameters(p)
    uv,finite = [ct.constants(p,pole) for pole in (True,False)]
    de,dW,dZ,dh,tad = [w.Terms(a,0,g) for a,g in zip(uv,finite)]
    ds = -W/(Z-W)*(dW/W-dZ/Z)/2
    dv = ds+dW/(2*W)-de/e
    # The fermion part of closed_h is -dv/v + dZ_H/2.
    wave = 2*(w.Terms(shifts.closed_h(True),0,shifts.closed_h(False))+dv)
    # A(M^2) = M^2 (UV + 1 + log(mu^2/M^2)).
    def A(m2):
        return w.Terms(m2,0,m2*(1+w.mp.log(w.z/m2)))
    vector = 2*w.w*A(w.w)+w.z*A(w.z)
    scalar = 3*A(w.h)+2*A(w.w)+A(w.z)
    dt_over_v = -w.C*(w.dim(vector)-vector+w.h*scalar/2)/w.vev**2-tad
    return (c['dM2_H']+dh,dt_over_v,c['dv_over_v']+dv,c['dZ_HH']+wave)


def variation(energy,cosine,scale):
    w = shifts.weak
    s,h = w.mp.mpf(energy)**2,w.h
    t = -(s-4*h)*(1-cosine)/2
    u = 4*h-s-t
    dm,dt,dv,wave = constants()
    potential = (dm+dt)/h
    contact = -3*h/w.vev**2
    born = contact
    correction = contact*(potential-2*dv+2*wave)
    for x in (s,t,u):
        exchange = contact*3*h/(x-h)
        born += exchange
        correction += exchange*(2*potential-2*dv+2*wave+dm/(x-h))
    if correction.ir:
        raise ArithmeticError('Unexpected infrared counterterm')
    return float(born),*shifts.as_floats(correction,scale)


def run(args):
    if not (args.replay or args.reuse):
        generate(args.mg,args.ufo)
    folder = None if args.replay else compile_probe()
    base,rows = {},[]
    worst = {k:0. for k in ('tree','pole','order','angle','scale')}
    for scale in (1,2):
        a,b = (scan(folder,scale,mode) for mode in (4,5))
        mu = physical.inputs()['MZ']*scale
        for key,(B,V,P) in a.items():
            E,z = key
            tree,dP,dV = variation(E,z,scale)
            if not all(map(isfinite,(tree,dP,dV))):
                raise ArithmeticError('Invalid counterterm')
            worst['tree'] = max(worst['tree'],abs(tree-B))
            worst['pole'] = max(worst['pole'],abs(P+dP))
            for label,other in [('order',b[key]),('angle',a[E,-z])]:
                worst[label] = max(worst[label],max(abs(x-y) for x,y in zip(a[key],other)))
            total = V+dV
            if scale==1:
                base[key] = total
            else:
                worst['scale'] = max(worst['scale'],abs(total-base[key]))
            rows.append([E,z,mu,B,P,V.real,V.imag,dP,dV,P+dP,total.real,total.imag])
    print(worst)
    if max(worst.values())>1.e-11:
        raise ArithmeticError('Failed control')
    with open('hhhh.csv','w') as stream:
        output = csv.writer(stream,lineterminator='\n')
        output.writerow('energy cosine mu born bare_pole bare_re bare_im ct_pole ct_re pole re im'.split())
        output.writerows(rows)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reuse',action='store_true',help='rebuild the generated probes')
    group.add_argument('--replay',action='store_true',help='reuse saved logs')
    run(parser.parse_args())
