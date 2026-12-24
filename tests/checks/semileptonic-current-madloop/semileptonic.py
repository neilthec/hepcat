#!/usr/bin/env python3
"""MadLoop electroweak and gluon virtual corrections to semileptonic charged currents."""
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
sys.path.insert(0,str(HERE.parent/'pair-gluon-madloop'))
from pairs import decays, physical, GRID, MASS, GS, generate_log
import decay_shifts as shifts
sys.path.insert(0,str(HERE.parent/'neutral-pair-madloop'))
import portal
sys.path.insert(0,str(HERE.parent/'closed-hhhh-madloop'))
import scalar as hhhh

SLOTS = {'nu':'ve e+ > t b~','anti':'ve~ e- > t~ b',
         'nurev':'t b~ > ve e+','antirev':'t~ b > ve~ e-'}


def slots(inverse):
    return [name for name in SLOTS if name.endswith('rev')==inverse]


def generate(mg,ufo,inverse=False,orders=('QED','QCD')):
    decays.prepare(mg.resolve(),ufo.resolve())
    for charge,sector in product(slots(inverse),orders):
        name = charge+'_'+sector
        physical.pair.generate(name,['import model FullDecays-full',
                f'generate {SLOTS[charge]} QED=2 QCD=0 [virt={sector}]'])
        print(name,flush=True)

def channels(name):
    for b,f in product('eml','uct'):
        yield (b,f) if name.startswith('nu') else (b.upper(),f.upper())


def compile_probe(name):
    charge,sector = name.split('_')
    inverse = charge.endswith('rev')
    denominator = 36 if inverse else 4
    counts = ('2 Born, 172 loops, 30 R2, 0 UV' if sector=='QED' else
              '2 Born, 2 loops, 2 R2, 0 UV')
    if 'Contributing diagrams generated: '+counts not in Path(name+'.log').read_text():
        raise ValueError('Unexpected MadLoop content in '+name)
    folder, = Path(name,'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if (f'Process: {SLOTS[charge]} ' not in source
            or not re.search(rf'DATA IDEN/\s*{denominator}/',source)
            or not re.search(r'NCOMB\s*=\s*16\b',source)):
        raise ValueError('Unexpected process or spin count in '+name)
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver = (HERE/'current.f').read_text().replace('@PREFIX@',prefix)
    signs = '(-1.000000000000000D+00)*AMP(1)+(-1.000000000000000D\n     $ +00)*AMP(2)'
    born = (folder/'born_matrix.f').read_text()
    if ('JAMP(1,1) = '+signs+'\n' not in born
            or not re.search(r'CALL FFV.*AMP\(1\)',born)
            or not re.search(r'CALL FFS.*AMP\(2\)',born)):
        raise ValueError('Unexpected Born decomposition')
    # Capture each signed Yukawa coupling in an auxiliary call without
    # changing either of the two amplitudes used by MadLoop.
    path = folder/'mp_helas_calls_ampb_1.f'
    src = path.read_text()
    order = ('GC_39','GC_48') if charge in ('nu','antirev') else ('GC_30','GC_21')
    call, = [s for s in src.splitlines() if 'CALL MP_FFS' in s and 'AMP(2)' in s]
    if inverse:
        # The two quark Yukawas are already in an incoming scalar current.
        # Rebuild that current in a separate buffer before projecting it
        # on the same leptonic interaction as the original amplitude.
        source, = [s for s in src.splitlines() if 'CALL MP_FFS1_3_3' in s]
        leg = re.search(r'W\(1,\d+\)\)$',source)[0][:-1]
        if leg not in call:
            raise ValueError('Missing charged scalar in the Born terms')
    else:
        source = call
    if not all(v in source for v in order):
        raise ValueError('Unexpected Yukawa labels')
    if 'COMMON/YUKAWA_BORN/' not in src:
        src = src.replace('      IMPLICIT NONE',
            '      IMPLICIT NONE\n      COMPLEX*32 YUK(2)\n      COMMON/YUKAWA_BORN/YUK')
        extra = []
        if inverse:
            src = src.replace('COMPLEX*32 YUK(2)','COMPLEX*32 YUK(2),YCUR(6)')
        for i,v in enumerate(order[::-1],1):
            setup = source.replace(v,'(0.0E0_16,0.0E0_16)')
            if inverse:
                extra += [setup.replace(leg,'YCUR'),call.replace(leg,'YCUR').replace('AMP(2)',f'YUK({i})')]
            else:
                extra.append(setup.replace('AMP(2)',f'YUK({i})'))
        path.write_text(src.replace(call,'\n'.join([call,*extra])))
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd,target in ((Path(name,'Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,
                           stderr=subprocess.STDOUT)
    decays.neutral.vacuum.phase_probe(name,folder)
    decays.link_shell(name,folder)
    return folder


def scan(name,folder,beam,field,scale,phase,variant):
    cfg = portal.parameters('up',beam.lower(),field.lower(),scale)
    raw = Path(f'{name}-{beam}-{field}-{scale}-{variant}-{int(phase)}.raw')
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
    src = physical.inputs()[MASS[beam.lower()]]
    inverse = 'rev_' in name
    masses = [0.,src,cfg['MT'],cfg['MB']]
    expected = (masses[2:]+masses[:2] if inverse else masses)+[cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    if actual[:-1]!=expected or abs(actual[-1]-GS)>1.e-14:
        raise ValueError('Wrong masses or scale in '+str(raw))
    tables,parts = {},{}
    for line in lines:
        if line.startswith('TREE'):
            vals = list(map(float,line.split()[1:]))
            terms = [complex(a,b) for a,b in zip(vals[::2],vals[1::2])]
            terms = [-x for x in terms]
            if abs(sum(terms[2:])-terms[1])>1.e-15:
                raise ValueError('Yukawa components in '+str(raw))
            terms.pop(1)
            if abs(3*abs(sum(terms))**2-rows[key][0])>1.e-10*rows[()][0]:
                raise ValueError('Born components in '+str(raw))
            parts[point,key] = terms
            continue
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
        # At fixed spin MadLoop still averages the initial quark
        # colors. Preserve the color sum until the final average.
        rows[key] = tuple((9 if inverse else 1)*x for x in (born,pole,value,double))
    if set(tables)!=set(GRID):
        raise ValueError('Missing grid point')
    for rows in tables.values():
        if set(rows)!=set(product((-1,1),repeat=4))|{()} or rows[()][0]<=0:
            raise ValueError('Missing spin projections')
        for fixed,avg in zip(zip(*(v for k,v in rows.items() if k)),rows[()]):
            if abs(fsum(fixed)/4-avg)>1.e-10*rows[()][0]:
                raise ValueError('Inconsistent spin sum')
        for h in list(rows):
            if h and h[2 if inverse else 0]!=(-1 if name.startswith('nu') else 1):
                if max(map(abs,rows.pop(h)))>1.e-25*rows[()][0]:
                    raise ValueError('Nonzero sterile state in '+str(raw))
        rows[()] = tuple((1/9 if inverse else 2)*a for a in rows[()])
    return tables,parts


@lru_cache(None)
def charged_parameters():
    weak = shifts.weak
    c = weak.Bosons(weak.mz,weak.mw,weak.mh,4*weak.mp.pi/weak.e**2).counterterms()
    p = physical.inputs()
    ct = shifts.ct
    e,W,Z,H,_ = ct.parameters(p)
    uv,finite = [ct.constants(p,pole) for pole in (True,False)]
    dE,dW,dZ,dh,tad = [weak.Terms(a,0,b) for a,b in zip(uv,finite)]
    ds = -W/(Z-W)*(dW/W-dZ/Z)/2
    dg = c['dg_over_g']+dE/e-ds
    dW += c['dM2_W']
    return dg,dW


@lru_cache(None)
def variations(sector,beam,field,energy):
    """Return the vector variation and the two separate Yukawa variations."""
    beam,field = beam.lower(),field.lower()
    w = shifts.weak
    partner = dict(u='d',c='s',t='b')[field]
    u,Lu,Ru = shifts.field_shifts(field,sector)
    d,Ld,Rd = shifts.field_shifts(partner,sector)
    vector = (Lu+Ld)/2
    up = u+(Ru+Ld)/2
    down = d+(Lu+Rd)/2
    phase = [0.,0.,0.]
    if sector=='EW':
        dg,dW = charged_parameters()
        nu = portal.neutrino_field('n'+beam)
        dm,L,R = shifts.field_shifts(beam,'EW')
        common = 2*dg+nu/2+dW/(energy**2-w.w)
        vector += common+L/2
        scalar = common+dm+R/2-dW/w.w-hhhh.constants()[1]/(energy**2-w.w)
        up += scalar
        down += scalar
        # Transfer the weak absorptive shifts at each end of the
        # charged scalar to the longitudinal W representation.
        for f,j in ((field,1),(partner,2)):
            m,n = w.fermions[f][:2]
            if m>n+w.mw:
                mass,left,right = w.external(f,'F')
                left_u = w.external(f,'U')[1]
                delta = float(w.mp.im(left.finite-left_u.finite)/2)
                for k in range(3):
                    phase[k] += delta
                phase[j] += float(w.mp.im(mass.finite/m+(right.finite-left.finite)/2))
    return (vector,up,down),phase


@lru_cache(None)
def soft(sector,beam,field,energy,cosine):
    """Massive soft pole of 2 B*V divided by the Born square."""
    w = shifts.weak
    mp = w.mp
    a = w.fermions[beam.lower()][0]
    b,c = w.fermions[field.lower()][:2]
    E = mp.mpf(energy)
    s = E**2
    k = (s-a*a)/(2*E)
    r = (s+b*b-c*c)/(2*E)
    p = mp.sqrt(r*r-b*b)
    def cusp(z,timelike=False):
        x = mp.acosh(z)
        return (x-1j*mp.pi*timelike)/mp.tanh(x)-1
    pair = cusp((s-b*b-c*c)/(2*b*c),True)
    if sector=='QCD':
        return complex(4*w.C*shifts.strength(field.lower(),sector)*pair)
    incoming_up = cusp(((E-k)*r+k*p*cosine)/(a*b))
    incoming_down = cusp(((E-k)*(E-r)-k*p*cosine)/(a*c))
    return complex(4*w.C*w.e**2*((2*incoming_up+incoming_down)/3-2*pair/9))


def combine(name,folder,beam,field,scale,variant):
    sector = 'EW' if name.endswith('_QED') else 'QCD'
    real,imag = [scan(name,folder,beam,field,scale,phase,variant) for phase in (False,True)]
    tables = {}
    for point in GRID:
        re,im = real[0][point],imag[0][point]
        prediction = soft(sector,beam,field,*point)
        out = tables[point] = {}
        for spin in sorted(re):
            if not spin:
                continue
            B,P,V,D = re[spin]
            BI,PI,VI,DI = im[spin]
            terms = real[1][point,spin]
            shifts_by_term,phases = variations(sector,beam,field,point[0])
            if (B!=BI or D or DI or terms!=imag[1][point,spin]
                    or len(terms)!=len(shifts_by_term)):
                raise ValueError('Check Born projection and double pole')
            # Each variation multiplies a signed Born component.  Interfere
            # the result with the entire tree, including both scalar couplings.
            ct = []
            phase = 0.
            for partial,t,delta in zip(terms,shifts_by_term,phases):
                weight = sum(terms).conjugate()*partial
                if abs(weight.imag)>1.e-12*re[()][0]:
                    raise ValueError('Expected real Born weights')
                ct.extend(6*weight.real*x for x in shifts.as_floats(t,scale))
                phase += 6*weight.real*delta
            values = B,P+fsum(ct[::2]),PI,V+fsum(ct[1::2]),VI+phase,P,V,VI,*ct,phase
            err = abs(complex(values[1],PI)-B*prediction)/re[()][0]
            if (err>1.e-11 and variant=='shell') or not all(map(isfinite,values)):
                raise ValueError('Pole mismatch '+str((beam,field,scale,point,spin,err)))
            out[spin] = values
        out[()] = tuple(fsum(column)/(36 if 'rev_' in name else 2) for column in zip(*out.values()))
    return tables


def report(args,order):
    sector = 'EW' if order=='QED' else 'QCD'
    prefix = sector.lower()+'-'
    fixed = 'h1 h2 h3 h4 '
    key = 'beam field energy cosine mu '
    result = 'born ir_re ir_im re im'
    files = ['averaged','helicity','native-averaged','native-helicity','subtractions']
    with ExitStack() as stack:
        writers = {}
        for name in files:
            filename = name.replace('native-','native-'+prefix) if 'native-' in name else prefix+name
            out = csv.writer(stack.enter_context(open(filename+'.csv','w')),lineterminator='\n')
            header = key+(fixed if 'averaged' not in name else '')
            if name=='subtractions':
                header += 'bare_pole bare_re bare_im w_pole w_re up_pole up_re down_pole down_re phase'
            else:
                header += result
            out.writerow(header.split())
            writers[name] = out
        worst = {k:0. for k in ('scale','native')}
        diagnostic = csv.writer(stack.enter_context(open(prefix+'pole-checks.csv','w')),lineterminator='\n')
        diagnostic.writerow((key+'shell_error native_error native_status').split())
        physical_count = native_failures = 0
        for charge in slots(args.inverse):
            name = charge+'_'+order
            if args.replay:
                folder = None
            elif args.reuse:
                folder, = Path(name,'SubProcesses').glob('P*_*')
            else:
                folder = compile_probe(name)
            for beam,field in channels(name):
                labels = (field,beam) if args.inverse else (beam,field)
                base = {}
                for scale in (1,2):
                    mu = physical.inputs()['MU_R']*scale
                    shell = combine(name,folder,beam,field,scale,'shell')
                    native = combine(name,folder,beam,field,scale,'native')
                    for point,table in shell.items():
                        norm = table[()][0]
                        prediction = soft(sector,beam,field,*point)
                        def residual(rows):
                            return max(abs(complex(p,q)-prediction*b) for b,p,q,*_ in rows.values())/norm
                        primary,unmatched = residual(table),residual(native[point])
                        if primary>1.e-11:
                            raise ArithmeticError('Unexpected massive pole')
                        failed = unmatched>1.e-11
                        native_failures += failed
                        diagnostic.writerow([*labels,*point,mu,primary,unmatched,'FAIL' if failed else 'PASS'])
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
                            head = [*labels,*point,mu,*h]
                            writers[stem].writerow(head+list(values))
                            writers['native-'+stem].writerow(head+list(raw))
                            if h:
                                physical_count += 1
                                writers['subtractions'].writerow(head+list(row[5:]))
                print(beam,field,worst,flush=True)
        print('Native scalar-input soft-pole failures',native_failures,'of',physical_count//8)
        if physical_count!=576 or worst['scale']>1.e-10:
            raise ValueError('Incomplete coverage or inconsistent scale dependence')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reuse',action='store_true',help='reuse compiled probes')
    group.add_argument('--replay',action='store_true',help='recover from saved logs')
    parser.add_argument('--inverse',action='store_true',help='Quark beams with an outgoing lepton doublet')
    parser.add_argument('--order',choices=('QED','QCD'),action='append')
    parser.add_argument('--generated',action='store_true',help='Compile an existing unmodified MadLoop export')
    args = parser.parse_args()
    orders = args.order or ('QED','QCD')
    if not (args.reuse or args.replay or args.generated):
        generate(args.mg,args.ufo,args.inverse,orders)
    for order in orders:
        report(args,order)
