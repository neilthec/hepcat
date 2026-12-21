#!/usr/bin/env python3
"""Use generated MadLoop numerators at three continued pole masses."""
import argparse
import csv
from math import pi, sqrt
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent/'closed-hhhh-madloop'))
import scalar
sys.path.insert(0, str(here.parent/'charged-boson-madloop'))
import boson_pair as bp
pairs, physical = scalar.pairs, scalar.physical
channels = {'hhh':'h h', 'hzz':'z z', 'hww':'w- w+', 'zww':'w- w+',
            'htt':'t t~', 'ztt':'t t~', 'htt_QCD':'t t~', 'ztt_QCD':'t t~',
            'zzz':'z z', 'zhh':'h h'}


def generate(mg, ufo):
    pairs.decays.prepare(mg.resolve(), ufo.resolve())
    for name, daughters in channels.items():
        pairs.decays.export(name, name[0]+" > "+daughters)


def integral_calls(folder, groups):
    calls = []
    file = (folder/'loop_CT_calls_1.f').read_text().replace('\n     $ ', '')
    for line in file.splitlines():
        if not line.startswith('      CALL ML5_0_LOOP_'):
            continue
        n = int(line.split('_LOOP_')[1][0])
        raw = re.sub(r'DCMPLX\((\w+)\)', r'\1', line)
        parameters = raw[raw.index('(')+1:-1].split(',')
        legs, masses = parameters[-n-6:-n-3], parameters[-n-3:-3]
        rank, target, index = parameters[-3:]
        if n == 2 and parameters[:2] != ['1', '2']:
            raise ValueError('Unexpected pairing '+line)
        if (n not in (2, 3) or target != 'I_SO' or int(index) != len(calls)+1
                or sorted(legs)!=['1','2','3']):
            raise ValueError('Unexpected integral '+line)
        # CutTools rotates the masses by one position to put the last
        # propagator at the loop origin.
        args = [masses[-1], *masses[:-1]] + ['ZERO']*(3-n)
        calls.append('      CALL INTEGRATE({},{},{},LOOPCOEFS(0,1,{}),(/{} /),\n'
                     '     $ (/{}/)**2,W,REAL(MU_R,16),TOTAL)'.format(
                         n, index, rank, index, ','.join(legs), ','.join(args)))
    if len(calls)!=groups:
        raise ValueError('Incomplete loop inventory')
    return '\n'.join(calls)


def program(name, folder):
    body = (folder/'mp_compute_loop_coefs.f').read_text()
    groups = int(re.search(r'NLOOPGROUPS=(\d+)', body)[1])
    counts = dict(hhh=(62,21,10), hzz=(54,19,10), hww=(58,35,13), zww=(57,36,13),
                  htt=(27,11,4), ztt=(26,11,4), htt_QCD=(1,1,1), ztt_QCD=(1,1,1),
                  zzz=(46,46,0), zhh=(44,44,0))
    if 'NLOOPS={}, NLOOPGROUPS={}, NCTAMPS={}'.format(*counts[name]) not in body:
        raise ValueError('Unexpected loop or rational count')
    no_born = name in ('zzz','zhh')
    if 'NWAVEFUNCS=3,' not in body or ('NBORNAMPS=1)' not in body and not no_born):
        raise ValueError('Unexpected wave functions')
    # Use MadLoop declarations directly, including all common blocks.
    declarations = body[body.index('      USE ML5_0_POLYNOMIAL_CONSTANTS'):body.index('C     BEGIN CODE')]
    local = (folder/'mp_helas_calls_ampb_1.f').read_text()
    local = '' if no_born else local[local.index('C     Amplitude(s) for born'):local.index('C     At this point')]
    functions = (folder/'loop_matrix.f').read_text()
    functions = '\n'.join(re.findall(
        r'(?ms)^      (?:INTEGER FUNCTION|SUBROUTINE) ML5_0_ML5.*?^      END *$', functions))
    project = ''
    driver = (here/'continued.f').read_text()
    if no_born:
        # No tree exists here. MadLoop exports the outer product of the
        # signed color weights. The first purely bosonic weight is unity.
        driver = (driver[:driver.index('      BORN=AMP(1)')]+'      BORN=0\n      LOCAL=0\n'
                  +driver[driver.index('      MP_LOOP_REQ_SO_DONE'):])
        project = """      IF (CF_N(1,1).NE.1) ERROR STOP 'COLOR ORIGIN'
      DO I=1,NLOOPGROUPS
        IF (ANY(CF_N(:,I).NE.CF_N(:,1)*CF_N(I,1))) ERROR STOP 'COLOR RANK'
        LOOPCOEFS(:,I)=LOOPCOEFS(:,I)*CF_N(I,1)
      ENDDO"""
    integrals = integral_calls(folder,groups)
    if no_born:
        integrals = integrals.replace('LOOPCOEFS(0,1,','LOOPCOEFS(0,')
    templates = {'DECLARATIONS':declarations, 'PROJECT':project, 'LOCAL':local,
                 'INTEGRALS':integrals, 'FUNCTIONS':functions,
                 'MASS':'MDL_M'+name[1].upper(), 'PARENT':'MDL_M'+name[0].upper(),
                 'SPIN':'0' if name[0]=='h' else '2',
                 'SCALAR':'1' if name[1]=='h' else '0',
                 'TOP':'1' if name[1]=='t' else '0', 'COLOR':'3' if name[1]=='t' else '1',
                 'END':{'h':'0','t':'1','z':'2','w':'2'}[name[1]]}
    for label, replacement in templates.items():
        driver = driver.replace('@'+label+'@',replacement)
    return driver


def build(name, col):
    folder, = Path(name,'SubProcesses').glob('P*_*')
    (folder/'continued.f').write_text(program(name,folder))
    with Path(name+'.build').open('w') as log:
        def call(args,cwd):
            subprocess.run(args,cwd=cwd,stdout=log,stderr=subprocess.STDOUT,check=True)
        call(['make','-j1','libmodel','libdhelas'], Path(name,'Source'))
        call(['gfortran','-w','-O1','-fPIC','-ffixed-line-length-132','-I'+str(col/'modules'),
              'polynomial.f','mp_coef_construction_1.f','continued.f',str(here/'moments.f90'),
              '-L../../lib','-ldhelas','-lmodel','-L'+str(col),'-lcollier',
              '-Wl,-rpath,'+str(col),'-o','continued'],folder)
    return folder


def scan(name,folder,scale):
    card = Path(name,'Cards/param_card.dat')
    text = re.sub(r'(?m)# aS \(Note:.*$','# aS',card.read_text())
    p = physical.inputs()
    p.update(lamWS=0.,aS=pairs.GS**2/(4*pi))
    p['MU_R'] *= scale
    card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+',r'\g<1>0.0',physical.set_card(text,p)))
    with Path(f'{name}-{scale}.raw').open('w') as log:
        subprocess.run(['./continued'],cwd=folder,check=True,stdout=log,stderr=subprocess.STDOUT)


def extract(name,scale):
    """Retain individual linear projections before forming any spin sum."""
    text = Path(f'{name}-{scale}.raw').read_text()
    rows = {}
    groups = []
    inputs = 0
    largest = 0.
    expected = dict(hhh=21,hzz=19,hww=35,zww=36,htt=11,ztt=11,
                    htt_QCD=1,ztt_QCD=1,zzz=46,zhh=44)
    for line in text.splitlines():
        if line.startswith('INPUT'):
            inputs += 1
            p = physical.inputs()
            fields = 'MH MW MZ MU_R Me MM MTA MU MD MC MS MT MB'.split()
            p['MU_R'] *= scale
            if list(map(float,line.split()[1:])) != [p[field] for field in fields]:
                raise ValueError('Model inputs differ')
        if line.startswith('GROUP'):
            col = line.split()
            if int(col[1])!=len(groups)+1:
                raise ValueError('Group order')
            groups.append([complex(float(a),float(b)) for a,b in zip(col[4::2],col[5::2])])
        if line.startswith('RESULT'):
            col = line.split()
            key = tuple(map(int,col[1:5]))
            terms = tuple(complex(float(a),float(b)) for a,b in zip(col[5::2],col[6::2]))
            if len(groups)!=expected[name] or key in rows or len(terms)!=5:
                raise ValueError('Incomplete or duplicate projection')
            for value,parts in zip(terms[2:],zip(*groups)):
                if abs(value-sum(parts))>1.e-12:
                    raise ValueError('Group sum')
            largest = max(largest,max(abs(g[0]) for g in groups))
            groups = []
            rows[key]=terms
    states = {'h':1,'t':2,'z':3,'w':3}
    if len(rows)!=2*states[name[0]]*states[name[1]]**2:
        raise ValueError('Incomplete Cartesian basis')
    if groups or inputs!=1 or largest<1.e-6:
        raise ValueError('Missing input, unmatched groups or trivial test')
    for (ref,p,i,j),row in rows.items():
        if ref<0:
            continue
        # Rotate by pi about x. The longitudinal basis vectors carry an
        # extra minus and the top spin projections swap.
        sign = -1 if name[0]=='z' and p!=1 else 1
        if name[1]=='t':
            i,j=1-i,1-j
        elif name[1]!='h':
            sign *= (-1)**((i!=1)+(j!=1))
        mirror = rows[-1,p,i,j]
        if max(abs(a-sign*b) for a,b in zip(row,mirror))>1.e-14:
            raise ValueError(f'Failed reflected spin {name} {p} {i} {j}')
    return rows


def boson_shift(name,B):
    dz,dh,dt,dv,dw,dg,wave,mix,_,dgV,*_=bp.parameters()
    shifts = {'hhh':(dh+dt)/bp.H-dv+3*wave['h'],
              'hzz':dz/bp.Z-dv+wave['h']+2*wave['Z'],
              'hww':dw/bp.W-dv+wave['h']+2*wave['W'],
              'zww':dgV['Z']+2*wave['W']+wave['Z']+bp.S/bp.C*mix['Z']}
    return shifts.get(name,bp.Terms())*B,0j


def top_shift(name,B,i,j):
    """Independent real pole shifts in the continued two-component basis."""
    sector = 'QCD' if name.endswith('_QCD') else 'EW'
    charge = bp.mp.mpf(2)/3
    m = bp.weak.fermions['t'][0]
    dm,zl,zr = bp.shifts.field_shifts('t',sector)
    phase = 0
    if sector=='EW':
        phase = bp.mp.im(bp.weak.external('t','F')[1].finite
                         -bp.weak.external('t','U')[1].finite)
    if name[0]=='h':
        ct = dm+(zl+zr)/2
        if sector=='EW':
            ct += bp.shifts.scalar_common()
        return ct*B,1j*float(phase)*B/2
    base = extra = bp.Terms()
    if sector=='EW':
        base,extra = bp.shifts.vector_common()
    left = bp.mp.mpf('.5')-charge*bp.S**2
    right = -charge*bp.S**2
    E = bp.mp.sqrt(bp.Z)/2
    k = 1j*bp.mp.sqrt(m*m-E*E)
    if i==j:
        x = y = (2*i-1)*m
    else:
        x,y = [bp.mp.sqrt(2)*(E+h*k) for h in (1-2*i,2*i-1)]
    g = bp.E/(bp.S*bp.C)
    if abs(g*(left*x+right*y)-B)>1.e-12:
        raise ValueError('Top chiral decomposition differs')
    ct = (left*(base+zl)+charge*extra)*(g*x)+(right*(base+zr)+charge*extra)*(g*y)
    return ct,1j*float(phase)*complex(g*left*x)


def projections(name,scale):
    raw = extract(name,scale)
    if name[1]=='t':
        for i in (0,1):
            for j in (0,1):
                if name[0]=='h' or i==j:
                    terms = raw[1,0,i,j]
                else:
                    terms = [(a+1j*(2*i-1)*b)/sqrt(2) for a,b in
                             zip(raw[1,1,i,j],raw[1,2,i,j])]
                if name[0]=='h':
                    terms = [-u for u in terms]
                spin = ('-' if i==0 else '+')+('-' if j==0 else '+')
                yield spin,terms,top_shift(name,terms[0],i,j)
    else:
        for (reflect,p,i,j),terms in raw.items():
            if reflect<0:
                continue
            spin = ('zxy'[p] if name[0]=='z' else '')+(
                'ss' if name[1]=='h' else 'Lxy'[i]+'Lxy'[j])
            yield spin,terms,boson_shift(name,terms[0])


def data(name,scale):
    rows = {}
    for spin, (B,R2,V,U,I), (shift,phase) in projections(name,scale):
        u,i = complex(shift.uv),complex(shift.ir)
        c = complex(shift.finite+(shift.uv+shift.ir)*bp.mp.log(scale**2))
        proper = V+R2
        rows[spin] = [B,R2,U,I,proper,u,i,c,phase,U+u,I+i,proper+c+phase]
    return rows


def write(path):
    columns = ('born','r2','proper_uv','proper_ir','proper','ct_uv','ct_ir','ct',
               'external','uv','ir','total')
    rows = []
    for name in channels:
        primary = data(name,1)
        varied = data(name,2)
        scale_test = pole = 0.
        for spin,a in primary.items():
            b = varied[spin]
            pole = max(pole,abs(a[-3]),abs(b[-3]))
            for i in range(len(a)):
                delta = b[i]-a[i]
                if i in (4,7,11):
                    delta -= float(bp.mp.log(4))*(a[i-2]+a[i-1])
                scale_test = max(scale_test,abs(delta))
            for factor,values in ((1,a),(2,b)):
                group = 'qcd' if name.endswith('_QCD') else 'ew'
                rows.append([name[:3],group,float(bp.mp.sqrt(bp.Z))*factor,spin,
                             *[q for item in values for q in (item.real,item.imag)]])
        if pole>1.e-12 or scale_test>1.e-11:
            raise ArithmeticError('Residual pole or scale drift for '+name)
        print(f'{name:9} {2*len(primary):3} projections, max UV {pole:.3g}, scale {scale_test:.3g}')
    if len(rows)!=184:
        raise ValueError('Incomplete continued projections')
    with path.open('w',newline='') as out:
        writer = csv.writer(out,lineterminator='\n')
        writer.writerow(['process','sector','mu','spin']+[x+'_'+y for x in columns for y in ('re','im')])
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg5',type=Path)
    parser.add_argument('ufo',type=Path)
    parser.add_argument('collier',type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse',action='store_true')
    mode.add_argument('--replay',action='store_true')
    args = parser.parse_args()
    if not args.replay:
        if not args.reuse:
            generate(args.mg5,args.ufo)
        for name in channels:
            folder = build(name,args.collier.resolve())
            for scale in (1,2):
                scan(name,folder,scale)
    write(Path('projections.csv'))


if __name__=='__main__':
    main()
