#!/usr/bin/env python3
"""Independent MG5_aMC integration of lepton annihilation with W or exchange contributions."""
import argparse
import json
from pathlib import Path
import re
import shutil
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'native-neutral'))
import massive as fks
import report
from current_ct import TASKS, routine


def ordering(folder, legs):
    # MadGraph can reorder the daughters. Match particle labels before
    # evaluating the angle in the interference and counting FKS sectors.
    average = 36 if legs[0].lower() in fks.QUARKS else 4
    sub, = (folder/'SubProcesses').glob('P0_*')
    virtual, = sub.glob('V0_*')
    for path in [sub/'born.f', sub/'matrix_1.f', virtual/'loop_matrix.f']:
        values = re.findall(r'(?mi)^\s+DATA IDEN(?:_VALUES)?\s*/([^/]+)/',path.read_text())
        if not values or any(int(v)!=average for group in values for v in group.split(',')):
            raise ValueError('Unexpected spin average in '+str(path))
    return fks.ordering(folder,legs)


class Request(report.Request):
    def __init__(self,index,task=None):
        self.project_pair=fks.ew_isr.project_pair
        self.stable_soft=fks.ew_isr.stable_soft
        self.mode,self.index,self.cut='current',index,'veto'
        self.kind,self.legs,self.order=TASKS[index] if task is None else task
        self.command=fks.command(self.legs,self.order)
        self.name=' '.join(self.legs[:2])+' -> '+' '.join(self.legs[2:])
        self.keep_born=self.kind!='semileptonic' or self.order=='QCD'
        self.sectors=sum(self.radiates(x) for x in self.legs)
        self.beam_map=fks.ew_isr.patch if any(self.radiates(x) for x in self.legs[:2]) else None
        self.factor=2**sum(f.lower() in fks.NEUTRINOS for f in self.legs[:2])

    def verify_export(self,folder,proc,setting):
        if 'function soft_dot(' not in (folder/'SubProcesses/fks_singular.f').read_text():
            raise ValueError('Missing mass-resolved soft contractions')
        slots=ordering(folder,self.legs)
        cut=fks.measurement(self.legs,'veto')
        if (folder/'Cards/tagged.f').read_text()!=cut:
            raise ValueError('Unexpected cuts')
        fks.check_measurement(folder,cut)
        for k,v in dict(ptl=0.,etal=-1.,etaj=-1.,mll=0.,mll_sf=0.,drll=0.,drll_sf=0.).items():
            if float(setting(k))!=v:
                raise ValueError('Unexpected cut '+k)
        info=(proc/'fks_info.inc').read_text()
        emit=[i+1 for i,k in enumerate(slots) if self.radiates(self.legs[k-1])]
        for name,expected in [('I',[5]*self.sectors),('J',emit)]:
            values=report.audit.match('DATA FKS_'+name+r'_D\s*/([^/]+)/',info)
            if sorted(map(int,values.split(',')))!=expected:
                raise ValueError('Missing or extraneous FKS sectors')
        if (proc/'matrix_1.f').read_text().count('CALL EXT_FFV1_')!=self.sectors:
            raise ValueError('Missing stable radiation pole')
        ct=routine(self.kind,self.legs,self.order,slots[2])
        if ct not in (folder/'SubProcesses/BinothLHA.f').read_text():
            raise ValueError('Mismatched local variation')


def audit(index,work,task=None):
    req=Request(index,task)
    row=report.audit.audit(work,req)
    row.update(index=index,spin_factor=req.factor)
    print(json.dumps(row),flush=True)
    (work/'result.json').write_text(json.dumps(row,indent=2)+'\n')


def run(args,task=None):
    req = Request(args.index,task)
    kind, legs, order = req.kind, req.legs, req.order
    folder = Path('ref'+str(args.index))
    ufo = args.ufo.resolve(strict=True)
    root = fks.native.prepare(args.mg.resolve(strict=True),args.work.resolve())
    dest = root/'models/loop_qcd_qed_sm'
    fks.native.mg.check(not dest.is_symlink(),'Use a private EW input')
    shutil.copytree(ufo,dest,dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns('__pycache__','*.pyc','*.pkl'))
    model = fks.ew.prepare_ew(root)
    fks.ew_isr.fixed_beams(root)
    fks.native.export(folder,fks.command(legs,order),model)
    slots = ordering(folder,legs)
    print('Physical spin factor',req.factor,flush=True)
    fks.native.mg.integration_settings(folder,args.seed,args.points)
    def shift(q,beam):
        return routine(kind,legs,order,slots[2])
    fks.ew.configure_ew(folder,legs[2],legs[0],order,shift=shift)
    fks.select_ew(folder, include_born=req.keep_born)
    fks.card_settings(folder,args.grid)
    cut=fks.measurement(legs,'veto')
    (folder/'Cards/tagged.f').write_text(cut)
    fks.prepare_phase_space(folder,args.exponent,req.sectors,req.beam_map is not None)
    if req.beam_map:
        req.beam_map(folder,args.exponent)
    fks.native.mg.check(fks.native.mg.integrate(folder),'Native integration failed')
    fks.check_measurement(folder,cut)
    print(next((folder/'Events').glob('run_*/res_1.txt')).read_text(),flush=True)
    audit(args.index,Path.cwd(),task)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--list',action='store_true')
    p.add_argument('--audit',action='store_true')
    p.add_argument('--report',action='store_true')
    p.add_argument('--output',type=Path)
    p.add_argument('--hosts',type=Path,nargs='+')
    p.add_argument('--require-complete',action='store_true')
    p.add_argument('--index',type=int,choices=range(len(TASKS)))
    p.add_argument('--mg',type=Path)
    p.add_argument('--ufo',type=Path)
    p.add_argument('--work',type=Path)
    p.add_argument('--points',type=int,default=32768)
    p.add_argument('--grid',type=int,default=2048)
    p.add_argument('--seed',type=int)
    p.add_argument('--exponent',type=int,choices=(12,13),default=13)
    args=p.parse_args()
    if args.list:
        for i,(kind,legs,order) in enumerate(TASKS):
            print(i,' '.join(legs),kind,order,fks.command(legs,order),sep='\t')
    elif args.report:
        if not args.work or not args.hosts or not args.output:
            p.error('--report requires --work, --hosts and --output')
        report.run(args, [Request(i) for i in range(len(TASKS))])
    elif args.audit and args.index is not None and args.work:
        audit(args.index,args.work.resolve())
    else:
        if args.index is None or not args.work or not args.ufo or not args.mg:
            p.error('Supply --index, --work, --mg, --ufo')
        if args.seed is None:
            args.seed=324301+args.index
        if min(args.grid,args.points,args.seed)<=0:
            p.error('Provide positive settings')
        run(args)
