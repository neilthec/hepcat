#!/usr/bin/env python3
"""Check each MadFKS four-quark virtual order against independent MadLoop records.

Run after four-fks.py with --qp to request the high-precision MadLoop
integrands at every point. Only the diagnostic executable is rebuilt.
All native model inputs, analytic shifts and integration results are kept.
"""
import argparse
import csv
from math import fsum, isclose, isfinite
from pathlib import Path
import re
import runpy
import shutil
import subprocess
import sys
import tempfile

from four_quarks import HERE, channels, terms, routine

DRIVER=runpy.run_path(str(HERE.parent/'native-yukawa/ew-point.py'))
BASE=HERE.parents[1]/'checks/quark-pair-madloop'
POWERS=('EW6','EW4GG2','EW2GG4','GG6')


def references(group,beam,field):
    source=BASE/('averaged.csv' if group=='neutral' else group+'-averaged.csv')
    with source.open() as stream:
        rows=[row for row in csv.DictReader(stream)
              if (row['beam'],row['field'])==(beam,field)]
    grid={(float(v['energy']),float(v['cosine']),float(v['mu'])) for v in rows}
    expected={(e,c,s*float(terms.weak.mz)) for e,c in ((500.,.4),(800.,-.27)) for s in (1,2)}
    if len(rows)!=4 or grid!=expected:
        raise ValueError('Require two independent directions and two scales')
    return rows


def probe(sub,row,group,qp):
    e,c,mu=(row[f] for f in ('energy','cosine','mu'))
    log=sub/f'ew-point-{e}-{mu}.log'
    with log.open('w') as stream:
        subprocess.run(['./ew-point'],cwd=sub,text=True,input=f'{e} {c} {mu}\n1\n-1\n',
                       stdout=stream,stderr=subprocess.STDOUT,timeout=180,check=True)
    text=log.read_text()
    points=re.findall(r'(?m)^\s*POINT\s+(\S+)\s+(\S+)\s+(\d+)',text)
    if len(points)!=1 or not re.search(r'NUMBER OF POINTS PASSING THE CHECK\s+1\b',text):
        raise ValueError('Native pole failure')
    actual,total,status=points[0]
    if int(status)//100 not in (2,3) or (qp and int(status)//10!=32):
        raise ValueError('MadLoop status '+status)
    born=fsum(float(row['born_'+key]) for key in ('ew','mixed','gg'))
    orders=POWERS[:2] if group=='charged' else POWERS
    samples={}
    for line in re.findall(r'FOURPROBE (.+)',text):
        key,*data=line.split()
        finite,pole,ct,uv,g,mu2=map(float,data)
        name=POWERS[int(key)]
        if name in samples or not isclose(g,float(terms.GS),rel_tol=1e-13) or not isclose(
                mu2,float(mu)**2,rel_tol=1e-13):
            raise ValueError('Duplicate order or wrong coupling or scale')
        samples[name]=(finite+ct,pole+uv)
    if set(samples)!=set(orders):
        raise ValueError('Missing or spurious virtual orders')
    for k in POWERS:
        values=samples.get(k,(0.,0.))
        if not all(isfinite(x) for x in values) or (k not in orders and
                any(float(row[k+'_'+name])!=0 for name in ('re','ir_re'))):
            raise ValueError('Invalid virtual order '+k)
    err_born=abs(float(actual)-born)/born
    err_total=abs(float(total)-fsum(float(row[k+'_re']) for k in orders))/born
    err_finite=max(abs(samples[k][0]-float(row[k+'_re'])) for k in orders)/born
    err_single=max(abs(samples[k][1]-float(row[k+'_ir_re'])) for k in orders)/born
    print(group,row['beam'],row['field'],e,c,mu,status,len(orders),err_born,
          err_single,err_finite,err_total,sep='\t',flush=True)
    if not all(isfinite(v) and v<=tol for v,tol in zip((err_born,err_single,err_finite,err_total),
                                                       (1e-9,1e-8,1e-5,1e-5))):
        raise ValueError('Virtual order or total failed')


def replay(original,qp):
    case=original.name.removeprefix('ref')
    if not case.isdigit():
        raise ValueError('Expected refN in the four-quark order')
    task=list(channels())[int(case)]
    source=routine(*task)
    with tempfile.TemporaryDirectory(prefix='four-probe-') as tmp:
        folder=Path(tmp)
        for name in ('SubProcesses','Source','Cards','lib'):
            shutil.copytree(original/name,folder/name,symlinks=True,ignore=shutil.ignore_patterns('all_G*'))
        sub,=(folder/'SubProcesses').glob('P0_*')
        path=folder/'SubProcesses/BinothLHA.f'
        src=path.read_text()
        key='        virt_wgt=virt_wgt+os_ct(1,os_power)'
        if source not in src or src.count(key)!=1 or path.is_symlink() or (sub/path.name).resolve()!=path:
            raise ValueError('Unexpected four-quark counterterm')
        path.write_text(src.replace(key,"""        print *,'FOURPROBE ',os_power,virt_wgts(1,i),
     &         virt_wgts(2,i),os_ct(:,os_power),g,qes2
"""+key))
        try:
            DRIVER['build'](sub,qp,gs=float(terms.GS))
            for row in references(*task):
                probe(sub,row,task[0],qp)
        except Exception:
            logs=Path(tempfile.mkdtemp(dir=original.parent,prefix='four-point-failed-'))
            for path in sub.glob('ew-point-*.log'):
                shutil.copyfile(path,logs/path.name)
            print('Logs in',logs,file=sys.stderr)
            raise


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('export',type=Path,nargs='+')
    p.add_argument('--qp',action='store_true')
    args=p.parse_args()
    print('group','beam','field','energy','cosine','mu','status','orders','born_error',
          'single_error','finite_error','total_error',sep='\t')
    for folder in args.export:
        replay(folder.resolve(strict=True),args.qp)
