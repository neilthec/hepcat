#!/usr/bin/env python3
"""Native MG5_aMC integration for massive neutral-current ν f scattering.

No HEPCAT amplitudes, samples, subtraction terms or integration weights enter
the reference calculation. Only the report reader accesses the exported rates.
"""
import argparse
import json
from pathlib import Path
import re
import shutil
import sys

from variation import HERE, shift
from transfer_channels import channels

sys.path.insert(0, str(HERE.parents[1]/'native-neutral'))
import massive as fks
import report


TASKS = [(legs,order) for legs in channels() for order in
         (('QCD','QED') if legs[1].lower() in fks.QUARKS else ('QED',))]


def denominator(folder, legs):
    """Confirm both the MG incident spin/color averages and the particle order."""
    sub, = (folder/'SubProcesses').glob('P0_*')
    virtual, = sub.glob('V0_*')
    expected = 12 if legs[1].lower() in fks.QUARKS else 4
    for path in [sub/'born.f', virtual/'loop_matrix.f']:
        groups = re.findall(r'(?mi)^\s+DATA IDEN(?:_VALUES)?\s*/([^/]+)/',path.read_text())
        if not groups or any(int(v)!=expected for group in groups for v in group.split(',')):
            raise ValueError('Unexpected denominator in '+str(path))
    return fks.ordering(folder,legs)


class Request(report.Request):
    def __init__(self,index,tasks=TASKS,variation=shift):
        self.mode, self.index, self.cut = 'transfer', index, 'veto'
        self.legs, self.order = tasks[index]
        self.variation = variation
        self.command = fks.command(self.legs,self.order)
        a,b,c,d = self.legs
        self.name = f'{a} {b} -> {c} {d}'
        self.keep_born = self.order=='QED'
        self.sectors = 2
        self.factor = 2
        self.beam_map = fks.ew_isr.patch
        self.project_pair = fks.ew_isr.project_pair
        self.stable_soft = fks.ew_isr.stable_soft

    def verify_export(self,folder,proc,setting):
        slots = denominator(folder,self.legs)
        cut = fks.measurement(self.legs,self.cut,self.order)
        if (folder/'Cards/tagged.f').read_text()!=cut:
            raise ValueError('Unexpected transfer measurement')
        fks.check_measurement(folder,cut)
        for key,value in dict(ptl=0.,etal=-1.,etaj=-1.,mll=0.,mll_sf=0.,drll=0.,drll_sf=0.).items():
            if float(setting(key))!=value:
                raise ValueError('Unexpected cut '+key)
        info = (proc/'fks_info.inc').read_text()
        for name,expected in [('I',[5,5]),('J',[2,slots.index(4)+1])]:
            values = report.audit.match('DATA FKS_'+name+r'_D\s*/([^/]+)/',info)
            if sorted(map(int,values.split(',')))!=expected:
                raise ValueError('Unexpected FKS sectors')
        if 'function soft_dot(' not in (folder/'SubProcesses/fks_singular.f').read_text():
            raise ValueError('Missing stable soft contractions')
        if (proc/'matrix_1.f').read_text().count('CALL EXT_FFV1_')!=2:
            raise ValueError('Missing massive radiation poles')
        src = (folder/'SubProcesses/BinothLHA.f').read_text()
        if (self.variation(*self.legs[:2],self.order) not in src or
            ('call os_ew_shift(p(:,(/1,2,4,3/)),' in src)!=(slots[2]==4)):
            raise ValueError('Different local variation or order')


def audit(req,work):
    row = report.audit.audit(work,req)
    row.update(index=req.index,spin_factor=req.factor)
    print(json.dumps(row),flush=True)
    (work/'result.json').write_text(json.dumps(row,indent=2)+'\n')


def run(args,req):
    folder = Path("ref"+str(req.index))
    ufo = args.ufo.resolve(strict=True)
    root = fks.native.prepare(args.mg.resolve(strict=True),args.work.resolve())
    dest = root/'models/loop_qcd_qed_sm'
    fks.native.mg.check(not dest.is_symlink(),'Use a private EW model')
    shutil.copytree(ufo,dest,dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns('__pycache__','*.pyc','*.pkl'))
    model = fks.ew.prepare_ew(root)
    fks.ew_isr.fixed_beams(root)
    fks.native.export(folder,req.command,model)
    denominator(folder,req.legs)
    fks.native.mg.integration_settings(folder,args.seed,args.points)
    fks.ew.configure_ew(folder,req.legs[1],req.legs[0],req.order,
                        shift=lambda field,beam:req.variation(beam,field,req.order))
    fks.align_counterterm(folder,req.legs)
    fks.select_ew(folder,include_born=req.keep_born)
    fks.card_settings(folder,args.grid)
    cut = fks.measurement(req.legs,req.cut,req.order)
    (folder/'Cards/tagged.f').write_text(cut)
    fks.prepare_phase_space(folder,args.exponent,2,True)
    req.beam_map(folder,args.exponent)
    fks.native.mg.check(fks.native.mg.integrate(folder),'Native integration failed')
    fks.check_measurement(folder,cut)
    production, = (folder/'Events').glob('run_*/res_1.txt')
    print(production.read_text(),flush=True)
    audit(req,Path.cwd())


def execute(tasks,processes,variation,seed,description):
    p=argparse.ArgumentParser(description=description)
    p.add_argument('--channels',action='store_true',help='List physical process indices')
    p.add_argument('--list',action='store_true',help='List correction-order indices')
    p.add_argument('--audit',action='store_true')
    p.add_argument('--report',action='store_true')
    p.add_argument('--output',type=Path)
    p.add_argument('--hosts',type=Path,nargs='+')
    p.add_argument('--require-complete',action='store_true')
    p.add_argument('--index',type=int,choices=range(len(tasks)))
    p.add_argument('--mg',type=Path)
    p.add_argument('--ufo',type=Path)
    p.add_argument('--work',type=Path)
    p.add_argument('--points',type=int,default=32768)
    p.add_argument('--grid',type=int,default=2048)
    p.add_argument('--seed',type=int)
    p.add_argument('--exponent',type=int,choices=(12,13,14),default=13)
    args=p.parse_args()
    if args.channels:
        for i,(a,b,c,d) in enumerate(processes()):
            print(i,a,b,'->',c,d)
    elif args.list:
        for i,(legs,order) in enumerate(tasks):
            print(i,' '.join(legs),order,fks.command(legs,order),sep='\t')
    elif args.report:
        if not args.work or not args.hosts or not args.output:
            p.error('--report requires --work, --hosts and --output')
        report.run(args,[Request(i,tasks,variation) for i in range(len(tasks))])
    elif args.audit and args.index is not None and args.work:
        audit(Request(args.index,tasks,variation),args.work.resolve())
    else:
        if args.index is None or not args.work or not args.ufo or not args.mg:
            p.error('Supply --index, --work, --mg, --ufo')
        if args.seed is None:
            args.seed=seed+args.index
        if min(args.grid,args.points,args.seed)<=0:
            p.error('Provide positive settings')
        run(args,Request(args.index,tasks,variation))


if __name__=='__main__':
    execute(TASKS,channels,shift,667103,__doc__)
