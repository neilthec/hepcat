"""Prepare independent virtual and real photonic amplitudes with MadGraph."""
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys

sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'ew-photonic-madloop'))
import photonic as mg

ordinary=mg.physical.inputs()
os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                  OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
codes={'t':('MT',3,2/3),'b':('MB',3,-1/3),'m':('MM',1,-1.)}

def inputs(label):
    # The final fermion in the private two-species model is called t.
    # Set the pole and Yukawa masses together throughout.
    mass=ordinary[codes[label][0]]
    return dict(ordinary,MT=mass,ymt=mass)

def model(label):
    if label=='t':
        return 'NeutralPhoton'
    key='NeutralPhoton'+label
    dest=Path('MG/models')/key
    shutil.copytree('MG/models/NeutralPhoton',dest,ignore=shutil.ignore_patterns('*.pkl','__pycache__'))
    for filename in ['vertices','CT_vertices','CT_couplings','CT_parameters','couplings']:
        f=dest/(filename+'.py')
        s=f.read_text()
        if filename=='vertices':
            s=s.replace('C.GC_2})','C.GC_1})' if label=='b' else 'C.GC_3})')
            s=s.replace('C.GC_22,','C.GC_21,')
            if label=='m':
                s=s.replace('C.GC_23})','C.GC_24})')
        if filename=='couplings':
            # For a down-type fermion the neutral Goldstone sign flips.
            s=s.replace("value = 'yt/cmath.sqrt(2)'","value = '-(yt/cmath.sqrt(2))'")
        if filename in ('vertices','CT_vertices'):
            s=s.replace('L.FFV5','L.FFV3' if label=='b' else 'L.FFV4')
        if filename=='CT_couplings':
            s=s.replace("'tPhoton','2.0/3.0'","'tPhoton','-1.0/3.0'" if label=='b' else "'tPhoton','-1.0'")
            s=s.replace("'(yt/cmath.sqrt(2))","'(-(yt/cmath.sqrt(2)))")
            s=s.replace("'((cw*ee*complex(0,1))/(2.*sw))","'(-(cw*ee*complex(0,1))/(2.*sw))")
            if label=='m':
                s=s.replace("'(-(ee*complex(0,1)*sw)/(6.*cw))","'((ee*complex(0,1)*sw)/(2.*cw))")
        if filename in ('CT_couplings','CT_parameters'):
            s=s.replace('4.0/9.0','1.0/9.0' if label=='b' else '1.0')
        f.write_text(s)
    return key

def export(label,tag,real):
    name='real'+label if real else ('neutral2' if label=='t' else 'virt'+label)
    process='generate eminus eplus > t t~ '+ ('a' if real else '[virt=QED] --loop_filter=(n>2)*(loop_pdgs.count(22)>0)')
    script=f"""set automatic_html_opening False
set auto_update 0
set nb_core 1
set output_dependencies external
set ninja None
set collier None
set gauge Feynman
import model {tag}-full -modelname
{process}
output standalone {name} -f
quit
"""
    Path(name+'.mg5').write_text(script)
    with Path(name+'.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC',name+'.mg5'], stdout=log,stderr=subprocess.STDOUT,check=True)
    if real and '1 subprocesses (16 diagrams)' not in Path(name+'.log').read_text():
        raise ValueError('Unexpected real contribution count for '+name)
    if not real and '4 Born, 22 loops, 8 R2, 40 UV' not in Path(name+'.log').read_text():
        raise ValueError('Unexpected contribution count for '+name)
    if not Path(name,'Cards/param_card.dat').is_file():
        raise ValueError('Missing model export '+name)
    return name

def build(label,virtual):
    mg.physical.inputs=lambda:inputs(label)
    mg.compile_invariant_wrapper()
    directory=mg.compile_probe(virtual)
    mg.link_invariant_probe(directory)
    mg.POINTS=[(e,0.3) for e in (400.,500.,750.)]
    rows=mg.scan(directory,ordinary['Me'],0,probe='check_precision')
    # Compare to MadLoop Born values obtained using a different UFO.
    with (here.parent/'ew-pair-weak-madloop/combined.csv').open() as source:
        born={float(x['energy']):float(x['born']) for x in mg.csv.DictReader(source)
              if x['channel']=='e'+label and float(x['costheta'])==0.3}
    for _,energy,_,_,b,*_ in rows:
        if abs(b*codes[label][1]/(3*born[energy])-1)>1.e-12:
            raise ArithmeticError('Inconsistent reference Born with '+label)

def real_source(label):
    name='real'+label
    folder,=Path(name,'SubProcesses').glob('P*_*')
    card=Path(name,'Cards/param_card.dat')
    params=inputs(label)
    values={k:params[k] for k in ('Me','MT','MZ','MH','yme','ymt','aEWM1')}
    values['Gf']=float(format((mg.pi/params['aEWM1'])/(2**.5*(1-(params['MW']/params['MZ'])**2)*params['MW']**2),'.14e'))
    text=mg.physical.set_card(card.read_text(),values)
    card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+', r'\g<1>0.0', text))
    driver=(mg.physical.HERE/'real.f').read_text().replace('@HALF@','8')
    # Retain the unseparated MadGraph result and all 32 helicities.
    driver=driver[:driver.index('        RESULT(1:3)=ZERO')]+"""        WRITE(*,'(A,ES46.35E3)') 'RPHOTON',RESULT(0)
      ENDDO
 99   CONTINUE
      END
"""
    (folder/'check_sa.f').write_text(driver)
    with open(name+'.build','w') as log:
        for base in (Path(name,'Source/DHELAS'),Path(name,'Source/MODEL'),folder):
            subprocess.run(['make','-j1','-B','FFLAGS=-w -O2 -fPIC -ffixed-line-length-132 -freal-8-real-16 -std=legacy'],
                           cwd=base,stdout=log,stderr=subprocess.STDOUT,check=True)
    return folder

def verify_real(folder):
    with (mg.physical.HERE/'physical_real.csv').open() as stream:
        points=list(mg.csv.DictReader(stream))
    request=''.join(' '.join(row[k] for k in ('energy','r','c','z','phi'))+'\n' for row in points)
    ans=subprocess.run(['./check'],cwd=folder,input=request,text=True,
                       stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=True)
    values=[3*float(line.split()[1]) for line in ans.stdout.splitlines() if line.startswith('RPHOTON')]
    if len(values)!=len(points) or len(points)!=180:
        raise ArithmeticError('Incomplete real-photon sample')
    # The old binary64 calculation formed (p-k)^2-m^2 by subtraction.
    # Relative rounding error grows as 1/[r (1-|z|)] for a soft
    # photon collinear to a beam. Keep raw and conditioned residuals.
    diffs=[(abs(v/float(ref['total'])-1),float(ref['r']),abs(float(ref['z'])))
           for v,ref in zip(values,points)]
    worst=max(x for x,_,_ in diffs)
    scaled=max(x*r*(1-z) for x,r,z in diffs)
    regular=max(x for x,r,z in diffs if r>.01 and z<.99)
    print('Top radiation vs binary64. Raw, conditioned, interior',worst,scaled,regular,flush=True)
    if not (scaled<1.e-13 and regular<1.e-12):
        raise ArithmeticError('Real-photon sample changed')

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('mg5',type=Path)
    args=parser.parse_args()
    mg.prepare(args.mg5.resolve())
    mg.model()
    mg.neutral_model()
    for label in 'tbm':
        tag=model(label)
        export(label,tag,True)
        real=real_source(label)
        if label=='t':
            verify_real(real)
        virtual=export(label,tag,False)
        build(label,virtual)
