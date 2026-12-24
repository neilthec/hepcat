#!/usr/bin/env python3
"""Probe the native annihilation virtual in physical beam order at the exported host angles.

The independent integration and both public host projects remain immutable.
Only a disposable copy of MadFKS's check_poles driver receives the angles.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import runpy
import shutil
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
NATIVE = runpy.run_path(str(HERE/'annihilation-fks.py'))
CHECKS = runpy.run_path(str(HERE/'annihilation-points.py'))
require = CHECKS['require']
POINT = runpy.run_path(str(HERE.parent/'native-yukawa/ew-point.py'))


def driver(source, angles, flip, scale, gs):
    """Give MadLoop only kinematics. Reuse the same angle on initialization retries."""
    mark = '          CALL UPDATE_AS_PARAM()'
    require(source.count(mark)==1 and source.count("write(*,*) 'MU_R    = '")==1,
            'Unrecognized native driver')
    assignment = '      ren_scale = energy/2.0d0'
    require(source.count(assignment)==1 and math.isfinite(scale) and scale>0,
            'Unexpected check_poles scale')
    source=source.replace(assignment,'      ren_scale = '+format(scale,'.17e').replace('e','d'))
    values = []
    for i, c in enumerate(angles, 1):
        require(math.isfinite(c) and abs(c) < 1, 'Bad scattering angle')
        z = -c if flip else c
        values.append(f'          if(npointsChecked.eq.{i-1}) then\n'
                      f'             p_born(3,3)={z:.17e}\n'
                      '          endif')
    block = """
          if(nexternal.ne.5.or.nincoming.ne.2)
     $        error stop 'Expected 2 -> 2'
          if(abs(energy-500d0).gt.1d-10) error stop 'beam'
""" + '\n'.join(values).replace('e+', 'd+').replace('e-', 'd-') + """
          p_born(1,3)=sqrt(1d0-p_born(3,3)**2)
          p_born(2,3)=0d0
          p_born(1:3,3)=p_born(1:3,3)*
     $       sqrt(p_born(0,3)**2-pmass(3)**2)
          p_born(1:3,4)=-p_born(1:3,3)
"""
    require(math.isfinite(gs) and gs>0, 'Bad strong coupling')
    # In native check_poles the card coupling has not run to the integration scale.
    fixed = '          g=' + format(gs,'.17e').replace('e','d') + '\n'
    source = source.replace(mark,block+fixed+mark)
    return source.replace("          write(*,*) 'MU_R    = '",
                          "          write(*,*) 'ANGLEROW',npointsChecked+1,\n"
                          "     $     ret_code_ml,p_born(3,3),ren_scale\n"
                          "          write(*,*) 'MU_R    = '")


def replay(work, req, angles, scratch, model, qp):
    payload = json.loads((work/'result.json').read_text())
    require((payload['index'],payload['host_index'],payload['process'],payload['order']) ==
            (req.index,req.host_index,req.name,req.order) and payload['pole_pass']==20 and
            payload['exceptional']==0, 'Unverified or mismatched native order')
    src = work/f'ref{req.index}'
    slots = NATIVE['order_and_average'](src,req.legs)
    flip = slots[2]==4
    with TemporaryDirectory(dir=scratch) as tmp:
        root=Path(tmp)/'native'
        shutil.copytree(src,root,symlinks=True)
        sp=root/'SubProcesses'
        sub,=sp.glob('P0_*')
        probe = sp/'check_poles.f'
        virtual = sp/'BinothLHA.f'
        require(all(not p.is_symlink() and (sub/p.name).resolve()==p.resolve()
                    for p in (probe,virtual)), 'Expected private sources')
        card=(root/'Cards/run_card.dat').read_text()
        value,=re.findall(r'(?m)^\s*([0-9.eE+-]+)\s*=\s*mur_ref_fixed\b',card)
        require(re.search(r'(?mi)^\s*true\s*=\s*fixed_ren_scale\b',card),
                'Expected a fixed scale')
        require(math.isclose(float(value),model['scale'],rel_tol=1e-12) and
                math.isclose(model['alpha_s'],NATIVE['report'].ALPHA_S,rel_tol=1e-12),
                'Coupling/scale mismatch')
        gs=math.sqrt(4*math.pi*NATIVE['report'].ALPHA_S)
        probe.write_text(driver(probe.read_text(),angles,flip,float(value),gs))
        if qp:
            POINT['request_quadruple'](sub)
        old = virtual.read_text()
        mark = '      single=single+os_ct(2)'
        require(old.count(mark)==1 and NATIVE['shift'](req.source,req.legs,req.order,slots) in old,
                'Unexpected native local term')
        virtual.write_text(old.replace(mark,mark+"""
      write(*,*) 'ANGLERESULT',born_wgt,single,virt_wgt,double
"""))
        cmd = subprocess.run(['make','-j1','check_poles'],cwd=sub,text=True,
                             stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        require(cmd.returncode==0, 'Compilation failed\n'+cmd.stdout[-1300:])
        proc=subprocess.run(['./check_poles'],cwd=sub,input=f'{len(angles)}\n-1\n',
                            text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=300)
        log=proc.stdout
        probes = parse(log,angles,req,flip)
        require(proc.returncode==0 and len(probes)==len(angles) and
                len(re.findall(r'(?m)^\s*PASSED\s+',log))==len(angles),
                'Missing native phase-space samples\n'+log[-1200:])
        if qp:
            require(all(p[3]//10==32 for p in probes),'Missing quadruple rescue')
        return probes


def parse(log,angles,req,flip):
    probes=[]
    last=None
    norm=req.factor*(2 if req.legs[2]==req.legs[3] else 1)
    for line in log.splitlines():
        tok=line.split()
        if not tok:
            continue
        if tok[0]=='ANGLERESULT':
            last=[norm*float(x) for x in tok[1:]]
        if tok[0]=='ANGLEROW':
            i,code=map(int,tok[1:3])
            pz,scale=map(float,tok[3:])
            require(i==1+len(probes) and last and len(last)==4 and last[0]>0 and
                    all(math.isfinite(v) for v in last) and
                    abs(last[3]) < 1e-9*last[0] and code//100 in (2,3) and code%100//10 in (1,2),
                    'Unstable or incomplete MadLoop output '+repr((tok,last)))
            probes.append([*last[:3],code,-pz if flip else pz,scale])
            last=None
    return probes


def check(index, host, native, scratch, qp):
    _,source,legs=CHECKS['catalog']()[index]
    CHECKS['audit'](host,source,legs)
    inputs=json.loads((host/'inputs.json').read_text())
    grid=CHECKS['table'](host/'native/virtual.csv',',')
    angles=[float(x['cosine']) for x in grid]
    results={}
    for i,(h,*_) in enumerate(NATIVE['TASKS']):
        if h!=index:
            continue
        req=NATIVE['Request'](i)
        matched,=[p for parent in native if ((p:=parent/str(i))/'result.json').is_file()]
        results[req.order]=replay(matched,req,angles,scratch,inputs['model'],qp)
    observed=CHECKS['table'](host/'native/points.tsv')
    spinas={(float(r['cosine']),r['term']):float(r['spinas']) for r in observed
            if r['term'] in ('born','pole','virtual')}
    a,b=inputs['masses'][2:]
    momentum=math.sqrt((500**2-(a+b)**2)*(500**2-(a-b)**2))/1000
    for j,z in enumerate(angles):
        values={k:v[j] for k,v in results.items()}
        for name,(born,pole,finite,code,pz,scale) in values.items():
            require(math.isclose(pz,z*momentum,rel_tol=1e-10,abs_tol=1e-11) and
                    math.isclose(scale,float(grid[j]['mu']),rel_tol=1e-10),
                    'Physical point mismatch '+repr((z,pz,scale)))
        out=dict(index=index,process=req.name,cosine=z)
        norm=values['QED'][0]
        for order,r in values.items():
            out[order+'_code']=r[3]
            require(abs(r[0]-norm)<1e-7*norm,'Different direct Born normalizations')
        for k,v in (('born',norm),('pole',sum(r[1] for r in values.values())),
                    ('virtual',sum(r[2] for r in values.values()))):
            out['spinas_'+k]=spinas[z,k]
            out['native_'+k]=v
            out[k+'_error']=abs(v-spinas[z,k])/norm
        yield out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--index',type=int,required=True)
    parser.add_argument('--host',type=Path,required=True)
    parser.add_argument('--native',type=Path,nargs='+',required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--scratch',type=Path)
    parser.add_argument('--quadruple',action='store_true')
    a=parser.parse_args()
    rows=list(check(a.index,a.host,a.native,a.scratch,a.quadruple))
    with a.output.open('x') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    worst=max(rows,key=lambda x:max(v for k,v in x.items() if k.endswith('_error')))
    print(worst,flush=True)
    if any(v>1e-7 for k,v in worst.items() if k.endswith('_error')):
        raise SystemExit('Direct annihilation check needs review')


if __name__=='__main__':
    main()
