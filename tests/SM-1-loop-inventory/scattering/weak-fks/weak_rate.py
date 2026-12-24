#!/usr/bin/env python3
"""Direct native MadFKS integration for two different weak doublets."""
import argparse
import json
from pathlib import Path
import re
import shutil
import sys

from weak_ct import CASES, HERE, TASKS, variation

sys.path.insert(0,str(HERE.parents[1]/'native-neutral'))
import massive as fks
import report


def ordering(folder,legs):
    average = 4*3**sum(x.lower() in fks.QUARKS for x in legs[:2])
    proc, = (folder/'SubProcesses').glob('P0_*')
    virt, = proc.glob('V0_*')
    for path in [proc/'born.f',proc/'matrix_1.f',virt/'loop_matrix.f']:
        values = re.findall(r'(?mi)^\s+DATA IDEN(?:_VALUES)?\s*/([^/]+)/',path.read_text())
        if not values or any(int(v)!=average for group in values for v in group.split(',')):
            raise ValueError('Unexpected initial average in '+str(path))
    return fks.ordering(folder,legs)


class Request(report.Request):
    def __init__(self,index,tasks=TASKS,shift=variation):
        self.mode,self.index,self.cut = 'weak-transfer',index,'veto'
        self.legs,self.order = tasks[index]
        self.shift = shift
        self.command = fks.command(self.legs,self.order)
        self.name = ' '.join(self.legs[:2])+' -> '+' '.join(self.legs[2:])
        self.keep_born = self.order=='QED'
        self.sectors = sum(self.radiates(x) for x in self.legs)
        self.beam_map = fks.ew_isr.patch if any(self.radiates(x) for x in self.legs[:2]) else None
        self.factor = 2**sum(f.lower() in fks.NEUTRINOS for f in self.legs[:2])
        self.project_pair = fks.ew_isr.project_pair
        self.stable_soft = fks.ew_isr.stable_soft

    def verify_export(self,folder,proc,setting):
        slots = ordering(folder,self.legs)
        cut = fks.measurement(self.legs,self.cut,self.order)
        if (folder/'Cards/tagged.f').read_text()!=cut:
            raise ValueError('Unexpected two-fermion-pair cuts')
        fks.check_measurement(folder,cut)
        for k,v in dict(ptl=0.,etal=-1.,etaj=-1.,mll=0.,mll_sf=0.,drll=0.,drll_sf=0.).items():
            if float(setting(k))!=v:
                raise ValueError('Unexpected cut '+k)
        info = (proc/'fks_info.inc').read_text()
        emit = [i for i,k in enumerate(slots,1) if self.radiates(self.legs[k-1])]
        for name,expected in [('I',[5]*self.sectors),('J',emit)]:
            values = report.audit.match('DATA FKS_'+name+r'_D\s*/([^/]+)/',info)
            if sorted(map(int,values.split(',')))!=expected:
                raise ValueError('Missing or extraneous FKS sectors')
        if (proc/'matrix_1.f').read_text().count('CALL EXT_FFV1_')!=self.sectors:
            raise ValueError('Missing stable radiation pole')
        if 'function soft_dot(' not in (folder/'SubProcesses/fks_singular.f').read_text():
            raise ValueError('Missing resolved soft terms')
        if self.shift(self.legs,self.order,slots[2]) not in (folder/'SubProcesses/BinothLHA.f').read_text():
            raise ValueError('Different local variation')


def run(args,req):
    folder = Path('ref'+str(args.index))
    ufo = args.ufo.resolve(strict=True)
    root = fks.native.prepare(args.mg.resolve(strict=True),args.work.resolve())
    dest = root/'models/loop_qcd_qed_sm'
    fks.native.mg.check(not dest.is_symlink(),'Use a private model')
    shutil.copytree(ufo,dest,dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns('__pycache__','*.pyc','*.pkl'))
    model = fks.ew.prepare_ew(root)
    fks.ew_isr.fixed_beams(root)
    fks.native.export(folder,req.command,model)
    slots = ordering(folder,req.legs)
    fks.native.mg.integration_settings(folder,args.seed,args.points)
    fks.ew.configure_ew(folder,req.legs[2],req.legs[0],req.order,
                        shift=lambda q,beam:req.shift(req.legs,req.order,slots[2]))
    fks.select_ew(folder,include_born=req.keep_born)
    fks.card_settings(folder,args.grid)
    cut = fks.measurement(req.legs,req.cut,req.order)
    (folder/'Cards/tagged.f').write_text(cut)
    fks.prepare_phase_space(folder,args.exponent,req.sectors,req.beam_map is not None)
    if req.beam_map:
        req.beam_map(folder,args.exponent)
    fks.native.mg.check(fks.native.mg.integrate(folder),'Native integration failed')
    fks.check_measurement(folder,cut)
    production, = (folder/'Events').glob('run_*/res_1.txt')
    print(production.read_text(),flush=True)
    row = report.audit.audit(Path.cwd(),req)
    print(json.dumps(row),flush=True)
    Path('result.json').write_text(json.dumps(row,indent=2)+'\n')


def main(cases=CASES,tasks=TASKS,request=Request,seed=864211,description=__doc__):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('--channels',action='store_true')
    parser.add_argument('--list',action='store_true')
    parser.add_argument('--report',action='store_true')
    parser.add_argument('--audit',action='store_true')
    parser.add_argument('--hosts',nargs='+',type=Path)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--require-complete',action='store_true')
    parser.add_argument('--index',type=int,choices=range(len(tasks)))
    for flag in ('mg','ufo','work'):
        parser.add_argument('--'+flag,type=Path)
    parser.add_argument('--points',type=int,default=32768)
    parser.add_argument('--grid',type=int,default=2048)
    parser.add_argument('--exponent',type=int,choices=(12,13,14),default=13)
    parser.add_argument('--seed',type=int)
    args = parser.parse_args()
    if args.channels:
        for i,(a,b,c,d) in enumerate(cases):
            print(i,a,b,'->',c,d)
    elif args.list:
        for i in range(len(tasks)):
            r = request(i)
            print(i,r.name,r.order,r.command,sep='\t')
    elif args.report:
        if not args.work or not args.hosts or not args.output:
            parser.error('Supply --work, --hosts, --output')
        report.run(args,[request(i) for i in range(len(tasks))])
    elif args.audit:
        if args.index is None or not args.work:
            parser.error('Supply --index and --work')
        print(json.dumps(report.audit.audit(args.work.resolve(),request(args.index))))
    else:
        if args.index is None or not args.work or not args.mg or not args.ufo:
            parser.error('Supply --index, --work, --mg, --ufo')
        if args.seed is None:
            args.seed = seed+args.index
        if min(args.grid,args.points,args.seed)<=0:
            parser.error('Settings must be positive')
        run(args,request(args.index))


if __name__=='__main__':
    main()
