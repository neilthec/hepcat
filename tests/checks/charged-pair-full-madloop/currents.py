#!/usr/bin/env python3
"""MadLoop electroweak virtual correction to charged lepton annihilation."""
import argparse
from contextlib import ExitStack
import csv
from functools import lru_cache
from itertools import combinations, product
from math import fsum, isfinite, log
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'pair-gluon-madloop'))
from pairs import decays, physical, GRID, MASS, GS, generate_log
import decay_shifts as shifts
from residues import cut

sys.path.insert(0,str(HERE.parent/'neutral-pair-madloop'))
import portal
sys.path.insert(0,str(HERE.parent/'closed-hhhh-madloop'))
import scalar as hhhh

SLOTS = {k:portal.SLOTS[k] for k in ('lepton','up','down')}
COUNTS = {'lepton':(385,79),'up':(443,88),'down':(443,87)}
BEAMS = 'eml'


def generate(mg,ufo):
    decays.prepare(mg.resolve(),ufo.resolve())
    for name,daughters in SLOTS.items():
        physical.pair.generate(name,['import model FullDecays-full',
            f'generate e- e+ > {daughters} QED=2 QCD=0 [virt=QED]'])
        print('Generated',name,flush=True)


def compile_probe(name):
    loops,rational = COUNTS[name]
    counts = f'4 Born, {loops}(+3) loops, {rational} R2, 0 UV'
    if 'Contributing diagrams generated: '+counts not in Path(name+'.log').read_text():
        raise ValueError('Unexpected MadLoop content in '+name)
    folder, = Path(name,'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if (f'Process: e- e+ > {SLOTS[name]} ' not in source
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


def channels(name):
    if name=='lepton':
        yield from combinations(BEAMS,2)
    else:
        yield from product(BEAMS,{'up':'uct','down':'dsb'}[name])


def scan(name,folder,beam,field,scale,phase,variant):
    cfg = portal.parameters(name,beam,field,scale)
    raw = Path(f'{beam}-{field}-{scale}-{variant}-{int(phase)}.raw')
    if folder:
        generate_log(name,folder,cfg,4,phase,variant,raw)
    text = raw.read_text()
    for k,v in [('MLReductionLib',1),('CTModeRun',4),('ImprovePSPoint',1),
                ('HelicityFilterLevel',0),('UseLoopFilter','F'),('UseQPIntegrandForCutTools','T')]:
        if not re.search(r'(?m)^ +> '+k+r'\s*=\s*'+str(v)+r'\s*$',text):
            raise ValueError('Unexpected '+k+' in '+str(raw))
    if 'is unstable' in text:
        raise ValueError('Unstable reduction in '+str(raw))
    lines = text.splitlines()
    record, = [r for r in lines if r.startswith('INPUT')]
    actual = list(map(float,record.split()[1:]))
    src,target = [physical.inputs()[MASS[x]] for x in (beam,field)]
    expected = [src,src,target,target,cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    if actual[:-1]!=expected or abs(actual[-1]-GS)>1.e-14:
        raise ValueError('Wrong masses or scale in '+str(raw))
    tables = {}
    for line in lines:
        if not line.startswith(('ALL ','FIXED ')):
            continue
        marker,*values,status = line.split()
        if status!='120' or not all(map(isfinite,map(float,values))):
            raise ValueError('Failed reduction in '+str(raw))
        if marker=='ALL':
            point = tuple(map(float,values[:2]))
            if point in tables:
                raise ValueError('Repeated point')
            rows = tables[point] = {}
            key = ()
        else:
            key = tuple(map(int,values[:4]))
        if key in rows:
            raise ValueError('Repeated spin')
        born,value,pole,double = map(float,values[-4:])
        rows[key] = (born,pole,value,double)
    if set(tables)!=set(GRID):
        raise ValueError('Missing grid point')
    for rows in tables.values():
        if set(rows)!=set(product((-1,1),repeat=4))|{()} or rows[()][0]<=0:
            raise ValueError('Missing spin projections')
        for fixed,avg in zip(zip(*(v for k,v in rows.items() if k)),rows[()]):
            if abs(fsum(fixed)/4-avg)>1.e-10*rows[()][0]:
                raise ValueError('Inconsistent spin sum')
    return tables


weak,mp = shifts.weak,shifts.mp


@lru_cache(None)
def constants():
    """Real model shifts evaluated independently of the loop samples."""
    prefactor,ds2,dZ = portal.universal()
    dH,dT,dv,_ = hhhh.constants()
    # g_Z^2 = 4 M_Z^2/v^2, e = g_Z s_W c_W.
    dE = prefactor/2+ds2/2*(1/weak.sw**2-1/weak.cw**2)
    return dE,ds2,dZ,dH,dT,dv,prefactor


def current(field,energy,h,a,cosine):
    """Left and right two-spinor products for one back-to-back pair."""
    m = weak.fermions[field][0]
    E = mp.mpf(energy)/2
    big = mp.sqrt(E+mp.sqrt(E**2-m**2))
    small = m/big
    u = (big,small) if h<0 else (small,big)
    v = (small,-big) if a<0 else (big,-small)
    # The y coordinate is purely imaginary. Store its imaginary part.
    # This uses the conjugate outgoing product in the scalar product.
    c = mp.mpf(cosine)
    s = mp.sqrt(1-c*c)
    axis = (1,h*s,0,h*c) if h==a else (0,c,h,-s)
    J = [tuple(x*u[0]*v[0] for x in axis),
         tuple(x*u[1]*v[1]*(1 if i==0 else -1) for i,x in enumerate(axis))]
    scalar = u[0]*v[1]+u[1]*v[0] if h==a else 0
    return J,scalar


@lru_cache(None)
def variation(beam,field,energy,cosine,spin):
    """Vary the chiral tree at fixed external spinors and model pole masses."""
    s = mp.mpf(energy)**2
    dE,ds2,dZ,dH,dT,dv,prefactor = constants()
    mi,_,Qi,ti = weak.fermions[beam]
    mf,n,Qf,tf = weak.fermions[field]
    Ai,Bi = ti-Qi*weak.sw**2,-Qi*weak.sw**2
    Af,Bf = tf-Qf*weak.sw**2,-Qf*weak.sw**2
    di,Li,Ri = shifts.field_shifts(beam,'EW')
    df,Lf,Rf = shifts.field_shifts(field,'EW')
    xi,hi = current(beam,energy,*spin[:2],1.)
    xf,hf = current(field,energy,*spin[2:],cosine)
    born = left = 0
    change = shifts.Terms()
    incoming = zip(xi,(Ai,Bi),(Li,Ri))
    outgoing = zip(xf,(Af,Bf),(Lf,Rf),(True,False))
    for (x,a,l),(y,b,r,is_left) in product(incoming,outgoing):
        J = x[0]*y[0]-sum(u*v for u,v in zip(x[1:],y[1:]))
        photon = J*Qi*Qf*weak.e**2/s
        neutral = J*a*b*(weak.e/(weak.sw*weak.cw))**2/(s-weak.z)
        born += photon+neutral
        if is_left:
            left += photon+neutral
        change += photon*(2*dE+l+r)
        change += neutral*(prefactor+l+r+dZ/(s-weak.z)-(Qi/a+Qf/b)*ds2)
    # The unphysical-scalar Born term equals the longitudinal complement
    # at the external poles. Its separate variation includes the tadpole.
    temporal = (Ai*xi[0][0]+Bi*xi[1][0])*(Af*xf[0][0]+Bf*xf[1][0])
    chi = -s/weak.z*temporal*(weak.e/(weak.sw*weak.cw))**2/(s-weak.z)
    higgs = -hi*hf*mi*mf/weak.vev**2/(s-weak.h)
    born += chi+higgs
    left += (chi+higgs)/2
    common = di+df-2*dv+(Li+Ri+Lf+Rf)/2
    change += chi*(common+(dZ-dT)/(s-weak.z))
    change += higgs*(common+dH/(s-weak.h))
    # Only external top quarks have a weak absorptive cut.
    phase = left*cut(mf,n)[2]
    if chi and mf>n+weak.mw:
        # In the metric calculation chi has a Yukawa coupling, with the
        # mean L,R field shift. In the transverse-plus-longitudinal
        # calculation its equivalent has the chiral Z weights.
        dm,l,r = weak.external(field,'U')
        phase += chi*mp.im(dm.finite/mf + (Af/(Af-Bf)-mp.mpf('.5'))*(r.finite-l.finite))
    weight = 2*born*(3 if field not in BEAMS else 1)
    return float(born*weight/2), change*weight, float(phase*weight)


def soft(beam,field,energy,cosine):
    """Massive pole of the complex 2 B*V in units of |B|^2."""
    result = sum(shifts.soft_pair(f,'EW',energy) for f in (beam,field))
    m,_,Qi,_ = weak.fermions[beam]
    n,_,Qf,_ = weak.fermions[field]
    E = mp.mpf(energy)/2
    p = mp.sqrt((E**2-m*m)*(E**2-n*n))
    def angle(c):
        x = mp.acosh((E**2-p*c)/(m*n))
        return x/mp.tanh(x)
    return result+float(8*weak.C*weak.e**2*Qi*Qf*(angle(cosine)-angle(-cosine)))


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
            tree,shift,phase = variation(beam,field,*point,spin)
            p,v = shifts.as_floats(shift,scale)
            values = B,P+p,PI,V+v,VI+phase,P,V,VI,p,v,phase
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
                header += 'bare_pole bare_re bare_im ct_pole ct_re phase'
            else:
                header += result
            out.writerow(header.split())
            writers[name] = out
        worst = {k:0. for k in ('scale','native')}
        diagnostic = csv.writer(stack.enter_context(open('pole-checks.csv','w')),lineterminator='\n')
        diagnostic.writerow((key+'shell_error native_error native_status').split())
        physical_count = native_failures = 0
        for name in SLOTS:
            if args.replay:
                folder = None
            elif args.reuse:
                folder, = Path(name,'SubProcesses').glob('P*_*')
            else:
                folder = compile_probe(name)
            for beam,field in channels(name):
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
        if physical_count!=(192 if args.inverse else 1344) or worst['scale']>1.e-10:
            raise ValueError('Incomplete coverage or inconsistent scale dependence')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reuse',action='store_true',help='reuse compiled probes')
    group.add_argument('--replay',action='store_true',help='recover from saved logs')
    parser.add_argument('--inverse',action='store_true',help='Three inverse charged-lepton pairs only')
    args = parser.parse_args()
    if args.inverse:
        # Relabel whole doublets in the MadLoop parameters before each probe.
        BEAMS = BEAMS[::-1]
        SLOTS = {'lepton':SLOTS['lepton']}
    run(args)
