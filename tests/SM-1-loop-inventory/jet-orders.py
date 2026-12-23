#!/usr/bin/env python3
"""Separate the QCD and electroweak contributions for a massive pair.

Run once per beam pair and flavour. Both orders use identical strata
and emissions. The hard gluon term is common and cancels from EW.
"""
import argparse
import ctypes as ct
import json
from math import fsum, hypot, isclose, isfinite, pi, sqrt
from pathlib import Path
import random
import subprocess
import sys
import tempfile


def calculation(args,root,beams,field):
    project=root/'project'
    subprocess.run([args.build/'hepcat-loop',args.models,*beams,field,field.upper(),
                    '--spinas',project],check=True)
    def provider(label,options):
        out=project/label
        subprocess.run([sys.executable,'-B',project/'run_hosts.py','--build',args.build,
                        '--spinas',args.spinas,'--models',args.models,'--output',out,
                        '--resolved-jets','--tag-pt','40','--jet-radius','.6','--jet-seed',str(args.jet_seed),
                        '--jet-draws',str(args.draws),'--seed',str(args.seed),'--radiation-samples','256',
                        '--build-only',*(['--yukawa-scale',str(args.yukawa_scale)]
                                        if args.yukawa_scale is not None else []),*options],check=True)
        return json.loads((out/'inputs.json').read_text()),(out/'provider/build/location').read_text()
    data,lib=provider('full',[])
    _,qcd=provider('strong',['--qcd-only'])
    if data['legs']!=[*beams,field,field.upper()] or data['energy_GeV']!=500 or data['abs_cos_max']!=.8:
        raise ValueError('Expected the model-1 benchmark crossing')
    def run(path):
        # Separate processes isolate the exported callbacks and static caches.
        f=Path(__file__).resolve()
        result=subprocess.check_output([sys.executable,'-B',str(f),'--evaluate',path,
                                        '--angles',str(args.angles),'--angle-seed',str(args.angle_seed)],text=True)
        return json.loads(next(line[7:] for line in result.splitlines() if line.startswith('RESULT ')))
    total,strong=run(lib),run(qcd)
    if total['hard_error']!=strong['hard_error']:
        raise ValueError('Inconsistent common radiation')
    a,b,c,d=data['masses']
    p=lambda x,y:sqrt((500**2-(x+y)**2)*(500**2-(x-y)**2))
    phase=389379338.*.8*p(c,d)/(16*pi*500**2*p(a,b))
    checks=[]
    for full,part in zip(total['rows'],strong['rows']):
        if not isclose(full[0],part[0],rel_tol=1e-11):
            raise ValueError('Born amplitudes differ')
        checks.append([phase*v for v in [full[0],part[6]-part[0],full[6]-part[6],part[6],full[6]]])
    result=dict(process=' '.join(beams)+' -> '+field+' '+field.upper(),points=len(checks),
                seed=args.seed,angle_seed=args.angle_seed,jet_seed=args.jet_seed,draws=args.draws)
    shared=total['hard_error']
    for key,x in zip(('born','qcd_change','ew_change','born_qcd','sum'),zip(*checks)):
        n=len(x)
        result[key+'_pb']=fsum(x)/n
        stat=sqrt(fsum((a-b)**2 for a,b in zip(x[::2],x[1::2])))/n
        result[key+'_error_pb']=hypot(stat,0 if key in ('born','ew_change') else shared)
    result['shared_error_pb']=shared
    if args.yukawa_scale is not None:
        if data.get('yukawa_scale_GeV')!=args.yukawa_scale:
            raise ValueError('Missing running Yukawa settings')
        result['yukawa_scale_GeV']=args.yukawa_scale
    return result


def evaluate(path,args):
    lib=ct.CDLL(path)
    f=lib.hc_coefficients
    f.argtypes=[ct.c_double,ct.POINTER(ct.c_double)]
    hard=lib.hc_jet_error_pb
    hard.restype=ct.c_double
    gen=random.Random(args.angle_seed)
    values=[]
    for i in range(args.angles):
        z=.8*((i//2+gen.random())*4/args.angles-1)
        v=(ct.c_double*7)()
        if f(z,v) or not all(map(isfinite,v)) or v[0]<=0 or abs(v[2]+v[4])>1e-7*v[0]:
            raise ValueError('Unresolved coefficient or pole at z='+str(z))
        values.append(list(v))
    error=hard()
    if not error>0:
        raise ValueError('Missing real-emission uncertainty')
    print('RESULT '+json.dumps(dict(rows=values,hard_error=error)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--evaluate',type=str,help=argparse.SUPPRESS)
    p.add_argument('--build',type=Path)
    p.add_argument('--models',type=Path,default=Path('models'))
    p.add_argument('--spinas',type=Path,default=Path('../spinas'))
    p.add_argument('--beam',nargs=2,default=['h','h'])
    p.add_argument('--quark',choices=list('udscbt'))
    p.add_argument('--yukawa-scale',type=float)
    p.add_argument('--output',type=Path)
    p.add_argument('--angles',type=int,default=64)
    p.add_argument('--seed',type=int,default=9351)
    p.add_argument('--angle-seed',type=int,default=63971)
    p.add_argument('--jet-seed',type=int,default=161322)
    p.add_argument('--draws',type=int,default=262144)
    args=p.parse_args()
    if args.angles<2 or args.angles%2:
        p.error('Use an even number of angles, two per stratum')
    if args.evaluate:
        evaluate(args.evaluate,args)
    else:
        if not (args.build and args.quark and args.output):
            p.error('Specify the build, quark and output JSON')
        with tempfile.TemporaryDirectory(prefix='hc-orders-') as tmp:
            result=calculation(args,Path(tmp),args.beam,args.quark)
            with args.output.open('x') as out:
                json.dump(result,out,indent=2,allow_nan=False)
                out.write('\n')
