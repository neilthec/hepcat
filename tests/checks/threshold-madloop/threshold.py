#!/usr/bin/env python3
"""Complex threshold projections of MadLoop numerator polynomials."""
import argparse
import csv
from functools import lru_cache
from itertools import product
from math import comb,pi
from pathlib import Path
import re
import subprocess
import sys

import mpmath as mp

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'closed-higgs-madloop'))
import probe as ml

channels = {'aatag': ('a a',44,44,0), 'agtag': ('g g',12,12,0),
            'azz': ('z z',44,44,0), 'ahh': ('h h',44,44,0),
            'ane': ('ve ve~',6,6,1), 'anm': ('vm vm~',6,6,1), 'anl': ('vt vt~',6,6,1),
            'ggg_QCD': ('g g',24,10,7), 'gtt_QCD': ('t t~',2,2,1)}
quarks = dict(u='MU', d='MD', c='MC', s='MS', t='MT', b='MB')

def tagged():
    import shutil
    target = Path('MG/models/TagPhoton')
    target.mkdir(exist_ok=True)
    for file in Path('MG/models/FullDecays').glob('*.py'):
        shutil.copy(file,target)
    file = target/'particles.py'
    previous = file.read_text()
    if previous.count('pdg_code = 22,')!=1:
        raise ValueError("Unexpected photon definition")
    file.write_text(previous.replace('pdg_code = 22,', 'pdg_code = 9000022,'))
    for name,process in [('aatag','a > a a [virt=QED]'),('agtag','a > g g [virt=QCD]')]:
        ml.physical.pair.generate(name,['import model TagPhoton-full', 'generate '+process])


def generate(mg,ufo):
    ml.pairs.decays.prepare(mg.resolve(),ufo.resolve())
    tagged()
    for name,(daughters,*_) in channels.items():
        if not name.endswith('tag'):
            ml.pairs.decays.export(name,name[0]+' > '+daughters)


def program(name,folder,catalog=channels,color_norm=None):
    body = (folder/'mp_compute_loop_coefs.f').read_text()
    _, loops, groups, local = catalog[name]
    if f'NLOOPS={loops}, NLOOPGROUPS={groups}, NCTAMPS={local}' not in body:
        raise ValueError('Unexpected loop, group or local term count')
    declarations = body[body.index('      USE ML5_0_POLYNOMIAL_CONSTANTS'):body.index('C     BEGIN CODE')]
    functions = (folder/'loop_matrix.f').read_text()
    functions = '\n'.join(re.findall(
        r'(?ms)^      (?:INTEGER FUNCTION|SUBROUTINE) ML5_0_ML5.*?^      END *$', functions))
    no_born = color_norm is None and name[0]=='a'
    local_terms = (folder/'mp_helas_calls_ampb_1.f').read_text()
    if local:
        start = 'C     Counter-term amplitude' if no_born else 'C     Amplitude(s) for born'
        local_terms = local_terms[local_terms.index(start):local_terms.index('C     At this point')]
    else:
        local_terms = ''
    calls = ml.integral_calls(folder,groups)
    base = (ml.here/'continued.f').read_text()
    body = (base[:base.index('      E0=')]+
            '      DO\n      READ(*,*,END=900) AX0\n'+
            base[base.index('      WL=ZERO'):base.index('      K0=REFLECT')]+
            '      READ(*,*) W(1:8,1:3)\n'+local_terms+'\n')
    project = ''
    if no_born:
        norm = 2 if name=='agtag' else 1
        # MadLoop only supplies the outer product of the color coefficients.
        # Reconstruct a signed amplitude by specifying the first weight.
        project = f"""      IF (CF_N(1,1).NE.{norm}) ERROR STOP 'COLOR ORIGIN'
      DO I=1,NLOOPGROUPS+NCTAMPS
        IF (ANY(CF_N(:,I)*{norm}.NE.CF_N(:,1)*CF_N(I,1))) ERROR STOP 'COLOR RANK'
      ENDDO
      DO I=1,NLOOPGROUPS
        LOOPCOEFS(:,I)=LOOPCOEFS(:,I)*CF_N(I+NCTAMPS,1)*{'(-0.25_16)' if norm==2 else '1'}
      ENDDO"""
        calls = calls.replace('LOOPCOEFS(0,1,','LOOPCOEFS(0,')
        body += '      BORN=0\n      LOCAL='+('AMPL(1,1)' if local else '0')+'\n'
    else:
        color = color_norm or (24 if name=='ggg_QCD' else 4)
        body = body.replace("      IF (ANY(CF_D.NE.1)) ERROR STOP 'COLOR'","")
        # Leave the entire scaleless sector out, including its R2.
        first = 2 if name=='ggg_QCD' else 1
        body += f"""      BORN=AMP(1)
      IF (ANY(CF_D(1:NCTAMPS,1).NE.1)) ERROR STOP 'LOCAL DENOM'
      LOCAL=SUM(AMPL(1,{first}:NCTAMPS)*CF_N({first}:NCTAMPS,1))/{color}
      WRITE(*,'(A,26ES44.33E3)') 'LOCAL',AMPL(1,:NCTAMPS)*CF_N(1:NCTAMPS,1)/{color}
      AMP(1)=1.0_16/{color}
"""
    body += base[base.index('      MP_LOOP_REQ_SO_DONE'):base.index('      WRITE(*,\'(A,4I4')]
    body += """      WRITE(*,'(A,I6,4ES44.33E3)') 'RESULT',AX0,BORN,LOCAL
      ENDDO
 900  CONTINUE
      END

@FUNCTIONS@

      SUBROUTINE INTEGRATE(N,ID,RANK,COEF,LEGS,SQ,W,MU,TOTAL)
      IMPLICIT NONE
      INTEGER N,ID,RANK,LEGS(3),SIZES(0:3)
      REAL*16 SQ(3),MU
      COMPLEX*32 COEF(0:*),W(20,3),TOTAL(3),Q(0:3),X
      DATA SIZES/1,5,15,35/
      IF (RANK<0.OR.RANK>3) ERROR STOP 'RANK'
      Q=CMPLX([2,-4,5,3],[1,2,-3,1],KIND=16)
      CALL MP_ML5_0_EVAL_POLY(COEF,RANK,Q,X)
      WRITE(*,'(A,6I5,75ES44.33E3)') 'GROUP',N,ID,RANK,LEGS,SQ,X,COEF(0:SIZES(RANK)-1)
      END
"""
    for label, replacement in [('DECLARATIONS',declarations),('FUNCTIONS',functions),
                               ('INTEGRALS',calls),('PROJECT',project)]:
        body = body.replace('@'+label+'@',replacement)
    return body


def build(name,catalog=channels,color_norm=None):
    folder, = Path(name,'SubProcesses').glob('P*_*')
    (folder/'continued.f').write_text(program(name,folder,catalog,color_norm))
    with Path(name+'.build').open('w') as log:
        def call(args,cwd):
            subprocess.run(args,cwd=cwd,stdout=log,stderr=subprocess.STDOUT,check=True)
        call(['make','-j1','libmodel','libdhelas'], Path(name,'Source'))
        call(['gfortran','-w','-O1','-fPIC','-ffixed-line-length-132',
              'polynomial.f','mp_coef_construction_1.f','continued.f',
              '-L../../lib','-ldhelas','-lmodel','-o','continued'],folder)
    return folder


def branch(label):
    # P is incoming, W carries outgoing momenta. These spinor phases
    # match three-gluon-reference, without importing any amplitudes.
    z = 2+mp.j
    scales = [1,2,1+mp.j]
    left = [s*mp.matrix([1,0]) for s in scales]
    right = [mp.matrix(b)/s for b,s in zip(([1,0],[0,z],[-1,-z]),scales)]
    if label=='angle':
        left,right = right,left
    refs = [mp.matrix([1,2]),mp.matrix([2,-1]),mp.matrix([1,mp.j])]
    return list(zip(left,right,refs))


def vector(m):
    return ((m[0,0]+m[1,1])/2,(m[0,1]+m[1,0])/2,
            (m[1,0]-m[0,1])/(2*mp.j),(m[0,0]-m[1,1])/2)


def waves(name,parameters):
    if name=='gtt_QCD':
        m = mp.mpf(parameters['MT'])
        sign = mp.matrix([[0,mp.mpf(1)/2],[0,0]])
        plus,minus = [mp.sqrt(m)*(mp.eye(2)+k*sign) for k in (1,-1)]
        p = [(0,-m,-mp.j*m,0),(m,m/2,mp.j*m/2,0),(-m,m/2,mp.j*m/2,0)]
        for index,e in enumerate(((1,0,0,0),(0,0,0,1),(0,1,mp.j,0))):
            for i,j in product(range(2),repeat=2):
                row = (*plus[i,:],*minus[i,:])
                col = (*plus[:,j],*minus[:,j])
                yield ('static',index,i,j),p,[e,row,col],1
    elif name in ('azz','ahh'):
        m = mp.mpf(parameters['MZ' if name=='azz' else 'MH'])
        p = [(0,-2*m,-2*mp.j*m,0),(m,m,mp.j*m,0),(-m,m,mp.j*m,0)]
        def axes(k):
            if name=='ahh':
                return [(1,0,0,0)]
            return [(k[i+1]/k[0],*mp.eye(3)[i,:]) for i in range(3)]
        first = [(-1,(1,0,0,-1)),(1,(1,0,0,1)),(0,(0,1,mp.j,0))]
        for (h,x),(i,y),(j,z) in product(first,enumerate(axes(p[1])),enumerate(axes(p[2]))):
            yield ('massive',h,i,j),p,[x,y,z],1
    else:
        for label in ('square','angle'):
            basis = branch(label)
            p = [vector(-a*b.T) for a,b,_ in basis]
            def polar(h,a,b,r):
                def wedge(u,v):
                    return u[0]*v[1]-u[1]*v[0]
                return mp.sqrt(2)*(r*b.T/wedge(r,a) if h>0 else a*r.T/wedge(r,b))
            if name.startswith('an'):
                def dual(v):
                    return mp.matrix([v[1],-v[0]])
                row,col = dual(basis[1][0]),dual(basis[2][1])
                for h in (-1,1):
                    A = polar(h,*basis[0])
                    E = [vector(A),(0,0,*row),(*col,0,0)]
                    yield (label,h,-1,1),p,E,(row.T*A*col)[0]
            else:
                for hs in product((-1,1),repeat=3):
                    E = [vector(polar(h,*b)) for h,b in zip(hs,basis)]
                    yield (label,*hs),p,E,1


def parameters(scale,f):
    p = ml.physical.inputs()
    p.update(lamWS=0.,aS=ml.pairs.GS**2/(4*pi))
    p['MU_R'] *= scale
    # The pure QCD vertex depends only on the mass in the external slot.
    if f:
        p['MT']=p['ymt']=p[quarks[f]]
    return p


def scan(name,folder,scale,f,make_inputs=parameters,make_waves=waves):
    card = Path(name,'Cards/param_card.dat')
    text = re.sub(r'(?m)# aS \(Note:.*$','# aS',card.read_text())
    p = make_inputs(scale,f)
    card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+',r'\g<1>0.0',ml.physical.set_card(text,p)))
    rows = []
    for i,(_,momentum,polar,_) in enumerate(make_waves(name,p)):
        rows.append(str(i))
        for k,e in zip(momentum,polar):
            for z in (*k,*e):
                rows.append('('+mp.nstr(mp.re(z),40)+','+mp.nstr(mp.im(z),40)+')')
    with Path(f'{name}{f}-{scale}.raw').open('w') as log:
        subprocess.run(['./continued'],cwd=folder,check=True,stdout=log,stderr=subprocess.STDOUT,
                       input='\n'.join(rows)+'\n',text=True)


def run():
    for name in channels:
        for f in (quarks if name=='gtt_QCD' else ['']):
            for scale in (1,2):
                yield name,scale,f


def powers():
    # MadLoop's Cartesian order, tested below with the generated polynomial evaluator.
    yield ()
    for i in range(4):
        yield (i,)
    for j in range(4):
        for i in range(j+1):
            yield (i,j)
    for k in range(4):
        for j in range(k+1):
            for i in range(j+1):
                yield (i,j,k)


def inv(p):
    return p[0]**2-sum(i**2 for i in p[1:])


def line(a,b,s,mu):
    """Moments of y^n / Delta and y^n log(mu^2 / Delta)."""
    R = mp.mpf
    if abs(s)<R('1e-40'):
        if a==b:
            J = [1/a/(n+1) for n in range(7)]
        else:
            J = [mp.log(b/a)/(b-a)]
            for i in range(1,7):
                J.append((R(1)/i-a*J[-1])/(b-a))
        K = [(mp.log(mu**2/b)+(b-a)*J[i+1])/(i+1) for i in range(5)]
    else:
        if a!=b or s==4*a:
            raise ValueError('Unexpected two-body invariant')
        rho = mp.sqrt(1-4*a/s)
        J = [2*(mp.log((1-rho)/(1+rho))+mp.j*mp.pi)/(s*rho)]
        J.append(J[0]/2)
        for i in range(2,7):
            J.append(J[-1]+(R(1)/(i-1)-a*J[-2])/s)
        K = [(mp.log(mu**2/a)+s*(2*J[i+2]-J[i+1]))/(i+1) for i in range(5)]
    return J,K


def soft(a,b,s,mu):
    """Strict static expansion before taking epsilon to zero."""
    if abs(a+b-s)>mp.mpf('1e-24') or a*b!=0 or a+b==0:
        raise ValueError('Unexpected singular triangle')
    L = mp.log(mu**2/(a+b))
    # t is the Feynman parameter of the massive line(s).
    # t=y for the adjoint, t=1-y for the Abelian product.
    def power(i):
        return (L/(i+1)+2*mp.mpf(1)/(i+1)**2,
                (-L/2 if i==1 else mp.mpf(1)/(i-1))/(a+b),
                (-mp.mpf(1)/2 if i==1 else mp.mpf(0))/(a+b))
    def total(i):
        if a==0:
            return power(i)
        return [sum((-1)**j*comb(i,j)*power(j)[k] for j in range(i+1))
                for k in range(3)]
    K,J,I = zip(*(total(i) for i in range(5)))
    return J,K,I


@lru_cache(None)
def tensor(n,degree,p,mass,mu,quadratic=None):
    """Direct simplex integration with the first two masses equal."""
    a,a1,b = mass
    if n==3 and a!=a1:
        raise ValueError('Unexpected ordering')
    if n==2:
        if degree>1:
            raise ValueError('Unexpected bubble')
        K = (quadratic or line)(a,a1,inv(p[0]),mu)[1]
        return [(1,0,K[0])]+[(-x/2,0,-x*K[1]) for x in p[0]]
    s = inv(p[1])
    if abs(inv(p[0]))>mp.mpf('1e-40') or abs(s-inv(p[2]))>mp.mpf('1e-40'):
        raise ValueError('Unexpected triangle')
    if a*b!=0 or (quadratic and abs(s-a-b)>mp.mpf('1e-24')):
        J,K = (quadratic or line)(a,b,s,mu)
        I = [0]*5
    else:
        J,K,I = soft(a,b,s,mu)

    def simplex(values,u,v):
        return sum((-1)**j*comb(u+1,j)*values[v+j] for j in range(u+2))/(u+1)

    def shift(indices,table):
        result = 0
        for choice in product(range(2),repeat=len(indices)):
            w = mp.fprod((p[2][i] if c else -p[0][i]) for i,c in zip(indices,choice))
            result += w*simplex(table,choice.count(0),choice.count(1))
        return result

    result = []
    for indices in powers():
        if len(indices)>degree:
            break
        uv,ir,finite = 0,-shift(indices,I),-shift(indices,J)
        for i in range(len(indices)):
            for j in range(i):
                if indices[i]!=indices[j]:
                    continue
                w = mp.mpf('.5') if not indices[i] else -mp.mpf('.5')
                others = tuple(v for k,v in enumerate(indices) if k not in (i,j))
                uv += w*shift(others,[mp.mpf(1)/(k+1) for k in range(5)])
                finite += w*shift(others,K)
        result.append((uv,ir,finite))
    return result


def triples(raw):
    return [mp.mpc(x,y) for x,y in zip(raw[::2],raw[1::2])]


def integral(name,row,p,mu,reduce=tensor):
    n,idx,rank,*legs = map(int,row[1:7])
    m = tuple(map(mp.mpf,row[7:10]))
    test,*c = triples(row[10:])
    q = [2+mp.j,-4+2*mp.j,5-3*mp.j,3+mp.j]
    terms = [v*mp.fprod(q[i] for i in indices) for indices,v in zip(powers(),c)]
    if (len(c)!=comb(4+rank,4)
            or abs(test-sum(terms))>mp.mpf('1e-28')*max(1,max(map(abs,terms)))):
        raise ValueError('Monomial check failed')
    if name=='ggg_QCD' and idx<=4:
        if any(m):
            raise ValueError('Massive term in assumed scaleless subset')
        return (0,0,0)
    if name=='ggg_QCD':
        target = ml.physical.inputs()[quarks['duscbt'[idx-5]]]
        if any(abs(mp.sqrt(x)-target)>mp.mpf('1e-28') for x in m):
            raise ValueError('Unexpected active flavor')
    table = reduce(n,rank,tuple(p[k-1] for k in legs),m,mu)
    return tuple(sum(a*b for a,b in zip(c,col))/(16*mp.pi**2) for col in zip(*table))


def read(name,scale,f,make_inputs=parameters,make_waves=waves,catalog=channels,reduce=tensor):
    p = make_inputs(scale,f)
    mu = mp.mpf(p['MU_R'])
    grid = list(make_waves(name,p))
    rows = {}
    checked = False
    groups = []
    with Path(f'{name}{f}-{scale}.raw').open() as stream:
        for line in stream:
            row = line.split()
            if not row:
                continue
            if row[0]=='INPUT':
                fields = 'MH MW MZ MU_R Me MM MTA MU MD MC MS MT MB'.split()
                if checked or list(map(float,row[1:]))!=[p[x] for x in fields]:
                    raise ValueError('Model inputs differ')
                checked = True
            if row[0]=='GROUP':
                if int(row[2])!=len(groups)+1:
                    raise ValueError('Group order')
                groups.append(integral(name,row,grid[len(rows)][1],mu,reduce))
            if row[0]=='RESULT':
                if int(row[1])!=len(rows) or len(groups)!=catalog[name][2]:
                    raise ValueError('Projection order')
                key,_,_,current = grid[len(rows)]
                B,R = triples(row[2:])
                uv,ir,finite = map(sum,zip(*groups))
                rows[key] = B,uv,ir,finite+R,R,max(abs(v[-1]) for v in groups),current,groups
                groups = []
    if groups or len(rows)!=len(grid) or not checked:
        raise ValueError('Incomplete projection')
    return rows


def check(x,y=0,tol='5e-16'):
    if abs(x-y)>mp.mpf(tol)*max(1,abs(x),abs(y)):
        raise ValueError(f'Unexpected projection {x} vs {y}')


def fmt(x):
    return mp.nstr(x,23)


def parts(*values):
    return [fmt(v) for x in values for v in (mp.re(x),mp.im(x))]


def zeros(name,scale,rows):
    p = parameters(scale,'')
    mixing = ml.bp.parameters()[7]['A']*(ml.bp.E/(2*ml.bp.S*ml.bp.C))
    if max(v[5] for v in rows.values())<mp.mpf('1e-4'):
        raise ValueError('No nonzero amplitudes in this cancellation test')
    reaction = {'aatag':'aaa','agtag':'agg'}.get(name,name)
    for key,(B,U,I,V,R,largest,current,_) in rows.items():
        check(B)
        check(I)
        xu = xv = 0
        if name.startswith('an'):
            xu = current*mixing.uv
            xv = current*(mixing.finite+mixing.uv*mp.log(scale**2))
        check(U+xu)
        check(V+xv)
        yield [reaction,p['MU_R'],*key,fmt(largest),*parts(U,V,R,xu,xv)]


def three(scale,rows):
    p = parameters(scale,'')
    # MP_VVV1_0 in the generated ALOHA basis differs from the stripped
    # all-incoming convention by -i. No rephasing is fitted to a table.
    for key,(B,U,I,V,R,largest,current,groups) in rows.items():
        check(I)
        check(R,-U)
        for f,(u,i,v) in zip('duscbt',groups[4:]):
            check(i)
            yield [f,p['MU_R'],*key,*parts(mp.j*B,mp.j*u,mp.j*(v+R/6),mp.j*R/6)]


def static(f,scale,rows):
    p = parameters(scale,f)
    block = rows['static',0,0,0]
    B,U,I,V,R = block[:5]
    check(B,2*mp.mpf(ml.pairs.GS)*p['MT'])
    spin = rows['static',1,0,1]
    check(spin[0],B)
    check(spin[1],U)
    check(spin[4],R)
    for key,entry in rows.items():
        _,axis,row,col = key
        if axis==1 and (row,col)==(0,1):
            continue
        for i,x in enumerate(entry[:5]):
            check(x/B,block[i]/B if axis==0 and row==col else 0)
    magnetic = []
    for data,charge in zip(spin[-1],block[-1]):
        magnetic.append([(x-y)/B for x,y in zip(data,charge)])
    # The two-gauge-boson topology is group 1, Abelian group 2.
    check(magnetic[0][0])
    check(magnetic[1][0])
    check(magnetic[1][1])
    check(magnetic[0][1],(spin[2]-I)/B)
    check(magnetic[0][2]+magnetic[1][2],(spin[3]-V)/B)
    # The ordinary-current vertex differs by a massless, zero-invariant
    # bubble multiplying the charge tensor. Keep both pole assignments.
    difference = 3*mp.mpf(ml.pairs.GS)**2/(16*mp.pi**2)
    values = [U/B,I/B,V/B,R/B,difference,-difference,
              magnetic[1][2],magnetic[0][1],magnetic[0][2]]
    for v in values:
        check(mp.im(v))
    return [f,p['MU_R'],*(fmt(mp.re(x)) for x in values)]


def export():
    mp.mp.dps = 60
    z,ggg,qqg = [],[],[]
    previous = {}
    for name,scale,f in run():
        rows = read(name,scale,f)
        if name=='gtt_QCD':
            qqg.append(static(f,scale,rows))
        elif name=='ggg_QCD':
            ggg.extend(three(scale,rows))
        else:
            z.extend(zeros(name,scale,rows))
        if scale==2:
            for k,(b,u,i,v,r,*_) in rows.items():
                b0,u0,i0,v0,r0,*_ = previous[k]
                for a,c in ((b,b0),(u,u0),(i,i0),(r,r0),(v,v0+(u+i)*mp.log(4))):
                    check(a,c)
        previous = rows
    for name,header,rows in (
            ('zeros','process mu branch h1 h2 h3 largest uv_re uv_im finite_re finite_im '
             'r2_re r2_im mix_uv_re mix_uv_im mix_re mix_im',z),
            ('triplet','field mu branch h1 h2 h3 born_re born_im uv_re uv_im finite_re finite_im '
             'r2_re r2_im',ggg),
            ('static','field mu f1_uv f1_ir f1_finite f1_r2 difference_uv difference_ir '
             'abelian adjoint_ir adjoint_finite',qqg)):
        print(name,len(rows))
        with open(name+'.csv','w',newline='') as fp:
            w = csv.writer(fp,lineterminator='\n')
            w.writerow(header.split())
            w.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse',action='store_true',help='reuse generated MadLoop directories')
    mode.add_argument('--replay',action='store_true',help='reuse saved numerator results')
    args = parser.parse_args()
    mp.mp.dps = 60
    if not (args.reuse or args.replay):
        generate(args.mg,args.ufo)
    if not args.replay:
        folders = {name:build(name) for name in channels}
        for name,scale,f in run():
            scan(name,folders[name],scale,f)
    export()


if __name__=='__main__':
    main()
