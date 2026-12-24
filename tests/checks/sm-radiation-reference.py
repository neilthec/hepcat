#!/usr/bin/env python3
"""Combine independent MadLoop virtual samples and MadGraph real trees.

The requested observable is a partonic two-body rate with a radiation
energy veto. The angle is measured in the rest frame of the two tagged
particles after a rotation-free boost. There are two independent draws
per angular stratum. All matrix elements here come from MG5_aMC.
"""
import argparse
import csv
import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
from pathlib import Path
from itertools import combinations
from collections import Counter
from math import pi, sqrt, log, asinh, acosh, sinh, tanh, expm1, hypot, fsum

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/'sm-loop-madloop'))
sys.path.insert(0, str(HERE.parents[1]/'csource/sm_loop_hosts'))
from generate import prepare
from sm_measurement import check_transfers, check_veto_reference, radiation_probes
from native_mg import NAMES, parameters, update_card

NAMES = dict(NAMES)
for name in 'udcsbt':
    NAMES[name], NAMES[name.upper()] = name, name+'~'
DRIVER = """      PROGRAM CHECK_REAL
      IMPLICIT NONE
      REAL*8 ZERO
      PARAMETER (ZERO=0D0)
      INCLUDE "coupl.inc"
      INCLUDE "nexternal.inc"
      REAL*8 P(0:3,5),A,PMASS(5),PRIOR(0:3,5),DIRECTION(3)
      REAL*8 QCM,K5,M34,SH,CH,AXIS(3),PCOM,E3,E4,PROJ
      INTEGER LEG
      IF (DIGITS(A).NE.113) ERROR STOP 'Need binary128 MadGraph'
      IF (NINCOMING.NE.2.OR.NEXTERNAL.LT.4.OR.NEXTERNAL.GT.5)
     $     ERROR STOP 'Expected two tagged particles and optional radiation'
      CALL SETPARA('param_card.dat')
      PMASS=ZERO
      INCLUDE "pmass.inc"
      IF (PMASS(5).NE.ZERO) ERROR STOP 'Expected massless radiation'
      DO
        P=ZERO
        READ(*,*,END=99) P(:,1:NEXTERNAL)
        PRIOR=P
C       Use the masses actually read by the generated UFO. Rebuild the
C       two incoming momenta in the CM before taking any scalar products.
        QCM=P(0,1)+P(0,2)
        K5=P(0,5)
        IF (QCM.LE.SUM(PMASS(1:2)).OR.K5.LT.ZERO.OR.2*K5.GE.QCM)
     $       ERROR STOP 'Invalid CM energy'
        PCOM=SQRT((QCM**2-(PMASS(1)+PMASS(2))**2)*
     $       (QCM**2-(PMASS(1)-PMASS(2))**2))/(2*QCM)
        P(1:2,1:2)=ZERO
        P(3,1)=PCOM
        P(3,2)=-PCOM
        P(0,1:2)=SQRT(PMASS(1:2)**2+PCOM**2)
C       Invert the rotation-free recoil boost and keep the direction
C       of leg 3. Normalize both directions before reconstructing the
C       tagged pair at exactly the required invariant mass.
        M34=SQRT(QCM*(QCM-2*K5))
        IF (M34.LE.SUM(PMASS(3:4))) ERROR STOP 'Below pair threshold'
        DIRECTION=ZERO
        IF (K5.GT.ZERO) THEN
          DIRECTION=P(1:3,5)/SQRT(SUM(P(1:3,5)**2))
          P(1:3,5)=K5*DIRECTION
        ENDIF
        SH=K5/M34
        CH=(QCM-K5)/M34
        PROJ=DOT_PRODUCT(DIRECTION,P(1:3,3))
        AXIS=P(1:3,3)+SH*(P(0,3)+SH*PROJ/(1+CH))*DIRECTION
        AXIS=AXIS/SQRT(SUM(AXIS**2))
        PCOM=SQRT((M34**2-(PMASS(3)+PMASS(4))**2)*
     $       (M34**2-(PMASS(3)-PMASS(4))**2))/(2*M34)
        E3=SQRT(PMASS(3)**2+PCOM**2)
        E4=SQRT(PMASS(4)**2+PCOM**2)
        PROJ=PCOM*DOT_PRODUCT(DIRECTION,AXIS)
        P(0,3)=CH*E3-SH*PROJ
        P(0,4)=CH*E4+SH*PROJ
        P(1:3,3)=PCOM*AXIS-SH*(E3-SH*PROJ/(1+CH))*DIRECTION
        P(1:3,4)=-PCOM*AXIS-SH*(E4+SH*PROJ/(1+CH))*DIRECTION
        IF (MAXVAL(ABS(P-PRIOR)).GT.1D-11*QCM)
     $       ERROR STOP 'Check CM frame, masses and leg order'
        IF (MAXVAL(ABS(SUM(P(:,1:2),2)-SUM(P(:,3:5),2))).GT.1D-28*QCM)
     $       ERROR STOP 'Reprojection lost momentum conservation'
        DO LEG=1,NEXTERNAL
          IF (ABS(P(0,LEG)**2-SUM(P(1:3,LEG)**2)-PMASS(LEG)**2)
     $         .GT.1D-28*QCM**2) ERROR STOP 'Reprojection failed'
        ENDDO
        CALL SMATRIX(P,A)
        WRITE(*,'(A,ES28.17E3)') 'EVENT',A
      ENDDO
 99   CONTINUE
      END
"""


def build_tree(data, boson):
    names=[NAMES[x] for x in data['legs']+([boson] if boson else [])]
    proc = ' '.join(names[:2])+' > '+' '.join(names[2:])
    orders = ' QED=3 QCD=3' if data['provider']=='quark_pair' else ''
    if data['provider']=='weak_transfer':
        orders=' QED=2 QCD=1' if boson=='G' else ' QED=3 QCD=0'
    d=Path('real'+boson)
    cfg=Path('MG/models/loop_qcd_qed_sm')
    values=parameters(data['model'])
    card=(cfg/'restrict_with_b_mass_no_widths.dat').read_text()
    (cfg/'restrict_physical.dat').write_text(
        update_card(card,dict(values,epsIR=1.234,epsUV=1.123)))
    script=d.with_suffix('.mg5')
    script.write_text(f"""set automatic_html_opening False
set auto_update 0
set output_dependencies external
set nb_core 1
set ninja None
set collier None
set gauge Feynman
import model loop_qcd_qed_sm-physical
generate {proc}{orders}
output standalone {d}
quit
""")
    with d.with_suffix('.log').open('w') as logstream:
        subprocess.run(['MG/bin/mg5_aMC',script],stdout=logstream,stderr=subprocess.STDOUT,check=True)
    folder,=d.glob('SubProcesses/P*_*')
    matrix=(folder/'matrix.f').read_text()
    if 'Process: '+proc not in matrix:
        raise ValueError('Check the MadGraph particle order '+proc)
    path=d/'Cards/param_card.dat'
    values.pop('MU_R')
    text=path.read_text()
    for key in ['epsIR','epsUV']:
        if not re.search(' # '+key+r'(\s|$)',text):
            values.pop(key)
    path.write_text(update_card(text,values))
    (folder/'check_sa.f').write_text(DRIVER)
    # The standalone generator may have compiled binary64 libraries already.
    # Promote every object, including the model and external wavefunctions.
    flags='FFLAGS=-w -O1 -fPIC -ffixed-line-length-132 -freal-8-real-16 -std=legacy'
    with d.with_suffix('.build').open('w') as logstream:
        for directory in (d/'Source/DHELAS',d/'Source/MODEL',folder):
            subprocess.run(['make','-j1','-B',flags],cwd=directory,
                           stdout=logstream,stderr=subprocess.STDOUT,check=True)
    # MG's standalone HELAS files may average over inactive neutrino
    # states. Compute the ratio of generated to physical denominators.
    den=int(re.search(r'DATA IDEN/\s*(\d+)',matrix).group(1))
    states={'G':16,'A':2,'h':1,'W+':3,'W-':3,'Z':3}
    for a in 'udcsbt':
        states[a]=states[a.upper()]=6
    physical=math.prod(1 if a.lower().startswith('n') else states.get(a,2)
                       for a in data['legs'][:2])
    allowed=2**sum(a.lower().startswith('n') for a in data['legs'][:2])
    # The integration uses a labeled soft leg and applies the hard
    # identical-particle divisor once in the two-body phase space.
    symmetry=math.prod(math.factorial(n) for n in Counter(names[2:]).values())
    if den not in {physical*symmetry,physical*allowed*symmetry}:
        raise ValueError(f'Unexpected real-emission denominator {den} vs {physical} x {symmetry}')
    print(proc,'generated average',den,'physical',physical,flush=True)
    return folder,den/physical


def sample_mg(project,events):
    folder,factor=project
    payload=''.join(' '.join(format(q,'.18g') for p in row for q in p)+'\n' for row in events)
    run=subprocess.run(['./check'],cwd=folder,text=True,input=payload,stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT,check=True)
    results=[float(l[5:]) for l in run.stdout.splitlines() if l.startswith('EVENT')]
    if len(results)!=len(events) or not all(math.isfinite(x) and x>=0 for x in results):
        (folder/'error.log').write_text(run.stdout)
        raise ValueError('Invalid MadGraph radiation sample')
    return factor*np.array(results)


def momentum(q,a,b):
    return sqrt((q-a-b)*(q+a+b)*(q+b-a)*(q+a-b))/(2*q)


def born(data,z):
    q=data['energy_GeV']
    m=data['masses']
    a,b=momentum(q,*m[:2]),momentum(q,*m[2:])
    t=sqrt((1-z)*(1+z))
    p=np.array([[0.,0.,a],[0.,0.,-a],[b*t,0.,b*z],[-b*t,0.,-b*z]])
    E=np.hypot([a,a,b,b],m)
    return E,p


def weights(data,row,boson):
    value=float(row['born'])
    model=data['model']
    q=np.array(data['outgoing_charge_thirds'])/3
    for i,j in combinations(range(4),2):
        if boson=='A':
            w=-model['alpha']*q[i]*q[j]*value/pi
        else:
            # Single color line with a final singlet, or the full four-quark metric.
            key='color'+str(i+1)+str(j+1)
            if data['provider'] in ('weak_transfer','quark_pair') and key not in row:
                raise ValueError('Four quarks need the complete color metric')
            color=float(row.get(key, -4*value/3 if i==2 and j==3 else 0.))
            w=-model['alpha_s']*color/pi
        if w:
            yield i,j,w


# Combine the two massive denominators with a unit-interval parameter
# x. Resolve either endpoint on a logit scale. In this parametrization
# the integral does not need a boost of the angular cut.
nodes,gw=np.polynomial.legendre.leggauss(192)


def massive_soft(data,legs,E,p):
    m=data['masses']
    logarithm=log(data['maximum_radiated_fraction']*data['energy_GeV']/data['model']['scale'])
    slope=norm=0.
    for i,j,w in legs:
        pair=(E[i]*E[j]-p[i]@p[j])/(m[i]*m[j])
        y=acosh(max(1.,pair))
        h=y/tanh(y)-1 if y>1.e-7 else y*y/3
        norm+=2*w*h
        # Integrate x=u/(1+u) with u=exp(t), using symmetry t <-> -t.
        # Denominator equals 2 u (cosh(t) + pair).
        t=(nodes+1)*(y+40)/2
        a,b=E[i]/m[i],E[j]/m[j]
        v=np.exp(-t)
        k=(1+v*v+2*pair*v)
        f=0.
        for gamma in ((a+v*b)/np.sqrt(k),(v*a+b)/np.sqrt(k)):
            r=np.arccosh(np.maximum(1.,gamma))
            f+=np.where(r<1e-6,1+r*r/3,r/np.maximum(1e-30,np.tanh(r)))
        A=asinh(np.linalg.norm(p[i])/m[i])
        B=asinh(np.linalg.norm(p[j])/m[j])
        slope+=w*((y+40)*np.dot(gw,pair*v/k*f)-A/tanh(A)-B/tanh(B))
    return -norm/2,norm*logarithm-slope


def remainder(data,legs,E,p,folder,rng,count):
    """Sample full recoil including the spin sum. Use a different axis
    partition and energy sampling from the HEPCAT implementation."""
    q=data['energy_GeV']
    emax=q*data['maximum_radiated_fraction']/2
    mass=np.array(data['masses'])
    radiators=sorted({l for i,j,w in legs for l in (i,j)})
    norms=np.linalg.norm(p,axis=1)
    axes=p/norms[:,None]
    x=rng.uniform(0,1,count)
    x=(np.arange(count)+x)/count
    rng.shuffle(x)
    rad=np.array(radiators)[rng.integers(len(radiators),size=count)]
    zero=np.array([0,1,0])
    a=axes[rad]
    y=np.arcsinh(norms[rad]/mass[rad])
    u=rng.uniform(size=count)
    t=(mass[rad]**2/(E[rad]+norms[rad]))/norms[rad]*np.expm1(2*y*u)
    phi=rng.uniform(0,2*pi,count)
    vec=((1-t)[:,None]*a+np.sqrt(t*(2-t))[:,None]*
          (np.cos(phi)[:,None]*zero+np.sin(phi)[:,None]*np.cross(a,zero)))
    dn={}
    pdf=0.
    for i in radiators:
        dn[i]=mass[i]**2/(E[i]+norms[i])+norms[i]/2*np.sum((axes[i]-vec)**2,axis=1)
        pdf+=norms[i]/(asinh(norms[i]/mass[i])*dn[i]*len(radiators))
    soft=0.
    for i,j,w in legs:
        d=E[i]*E[j]-p[i]@p[j]
        soft+=w*(2*d/(dn[i]*dn[j])-(mass[i]/dn[i])**2-(mass[j]/dn[j])**2)
    k=x*emax
    M=np.sqrt(q*(q-2*k))
    pp=np.sqrt((M**2-(mass[2]+mass[3])**2)*(M**2-(mass[2]-mass[3])**2))/(2*M)
    P=np.zeros((count,5,4))
    P[:,:2,0]=E[:2]
    P[:,:2,1:]=p[:2]
    P[:,4,0]=k
    P[:,4,1:]=k[:,None]*vec
    for i in [2,3]:
        e=np.hypot(pp,mass[i])
        proj=pp*(vec@axes[i])
        P[:,i,0]=((q-k)*e-k*proj)/M
        P[:,i,1:]=pp[:,None]*axes[i]+(k/M*(k*proj/(q-k+M)-e))[:,None]*vec
    if np.max(np.abs(P[:,:2].sum(axis=1)-P[:,2:].sum(axis=1)))>q*1.e-11:
        raise ValueError('Recoil check failed')
    r=sample_mg(folder,P)
    # E^2 dPhi_3/dPhi_2 after dividing out dE/E and the normalized solid angle.
    v=((k/(2*pi))**2*r*(q/M)*pp/norms[2]-soft)/(x*pdf)
    return float(np.mean(v))


def integrate(data,rows,work,samples,seed,output):
    q,cut=data['energy_GeV'],data['abs_cos_max']
    rng=np.random.default_rng(seed)
    m=data['masses']
    phase=389379338.*cut/(16*pi*q*q)*momentum(q,*m[2:])/momentum(q,*m[:2])
    if data['legs'][2]==data['legs'][3]:
        phase/=2
    results=[]
    maps={row.get('angle_map','') for row in rows}
    if maps!={''}:
        import sm_transfer_sampling as transfer
        if maps!={transfer.NAME}:
            raise ValueError('Unknown or inconsistent reference angular sampling')
    with (output/'integrand.csv').open('x') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow('cosine born virtual pole soft integrated_pole remainder weight'.split())
        for i,row in enumerate(rows):
            z=float(row['cosine'])
            x,jacobian=(transfer.measure(data,z) if row.get('angle_map') else ((1+z/cut)/2,1.))
            if not (math.isclose(float(row['energy']),q) and math.isclose(float(row['mu']),data['model']['scale'])
                    and (i//2)<=len(rows)*x/2<(i//2)+1):
                raise ValueError('Mismatched scale, energy or angular stratum')
            E,p=born(data,z)
            tree=float(row['born'])
            virt=float(row['ew_finite'])+float(row['qcd_finite'])
            pole=float(row['ew_single'])+float(row['qcd_single'])
            single=finite=hard=0.
            for boson,folder in work.items():
                pairs=list(weights(data,row,boson))
                a,b=massive_soft(data,pairs,E,p)
                single+=a
                finite+=b
                hard+=remainder(data,pairs,E,p,folder,rng,samples)
            if abs(single+pole)>1e-7*tree:
                raise ValueError('Reference pole cancellation failed at '+str(z))
            value=jacobian*(tree+virt+finite+hard)
            writer.writerow([z,tree,virt,pole,finite,single,hard,value])
            results.append(value*phase)
            stream.flush()
    rate=fsum(results)/len(results)
    err=sqrt(fsum((a-b)**2 for a,b in zip(results[::2],results[1::2])))/len(results)
    return rate,err


def check_points(data,work,output):
    """Independently construct recoil points for the host soft-limit probes."""
    q=data['energy_GeV']
    c,phi=.32,1.78
    axis=np.array([sqrt(1-c*c)*math.cos(phi),sqrt(1-c*c)*math.sin(phi),c])
    a,b=data['masses'][2:]
    rows=[]
    events=[]
    angles, fractions = radiation_probes(data)
    for z in angles:
        E,p=born(data,z)
        n=p[2]/np.linalg.norm(p[2])
        for w in fractions:
            k=q*w/2
            m=q*sqrt(1-w)
            u=momentum(m,a,b)
            boost=np.eye(4)
            boost[0,0]=(q-k)/m
            boost[0,1:]=boost[1:,0]=-k*axis/m
            boost[1:,1:]+=np.outer(axis,axis)*(k*k/(m*(m+q-k)))
            events.append([np.r_[E[0],p[0]],np.r_[E[1],p[1]],
                           boost@np.r_[hypot(u,a),u*n],boost@np.r_[hypot(u,b),-u*n],
                           np.r_[k,k*axis]])
            rows.append((z,w))
    with (output/'real.tsv').open('x') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(['z','boson','fraction','real'])
        for label,folder in work.items():
            for (z,w),value in zip(rows,sample_mg(folder,np.array(events))):
                writer.writerow([z,label,w,value])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--virtual',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--mg',type=Path,required=True)
    p.add_argument('--ufo',type=Path,required=True)
    p.add_argument('--samples',type=int,default=512)
    p.add_argument('--seed',type=int,default=87631)
    args=p.parse_args()
    start=Path.cwd()
    out=args.output.resolve()
    mg,ufo=args.mg.resolve(),args.ufo.resolve()
    data=json.loads(args.inputs.read_text())
    check_veto_reference(data)
    if data.get('radiation')!='massive subtraction' or args.samples<2:
        p.error('Requires massive-radiator subtraction and at least two real draws per angle')
    check_transfers(data['energy_GeV'], data['abs_cos_max'],
                    data['maximum_radiated_fraction'], data['masses'])
    with args.virtual.open() as f:
        rows=list(csv.DictReader(f))
    if not rows or len(rows)%2 or len({x['cosine'] for x in rows})!=len(rows):
        raise ValueError('Expected two independent samples in each angular stratum')
    ab=''.join(data['legs'][:2])
    if any(x['process']!=ab or x['field'] not in (data['legs'][2],''.join(data['legs'][2:])) for x in rows):
        raise ValueError('Wrong virtual process')
    folder=out/'work'
    folder.mkdir(parents=True,exist_ok=False)
    try:
        os.chdir(folder)
        prepare(mg,ufo)
        work={boson:build_tree(data,boson) for boson in (['A','G'] if data['real_gluon'] else ['A'])}
        check_points(data,work,out)
        if data['provider']=='gluon_quark' and data['real_gluon']:
            import sm_gluon_reference
            result,err=sm_gluon_reference.integrate(data,rows,work,args.samples,args.seed,out,sys.modules[__name__])
        else:
            result,err=integrate(data,rows,work,args.samples,args.seed,out)
        print('MadGraph + MadLoop',result,'+/-',err,'pb',flush=True)
        (out/'rates.tsv').write_text('value_pb\terror_pb\tangles\treal_per_angle\tseed\n'
            +f'{result}\t{err}\t{len(rows)}\t{args.samples}\t{args.seed}\n')
        (out/'inputs.json').write_text(json.dumps(data,indent=2)+'\n')
    finally:
        os.chdir(start)
    shutil.rmtree(folder)


if __name__=='__main__':
    main()
