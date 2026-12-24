#!/usr/bin/env python3
"""Independent MadFKS through all four mixed correction orders for q r -> q r."""
import argparse
from pathlib import Path
import re
import runpy

from quark_channels import channels
from spacelike import routine, NEUTRAL
import massive as fks
import report
import charge_soft

NATIVE = runpy.run_path(str(NEUTRAL/'four-fks.py'))
TASKS = list(channels())


def local(folder,legs):
    slots = fks.ordering(folder,legs)
    text = routine(legs)
    if slots[2]==4:
        text = text.replace('      mom=real(p,16)','      mom=real(p(:,(/1,2,4,3/)),16)')
    return text


class Request(report.Request):
    def __init__(self,index,tasks=TASKS):
        legs = tasks[index]
        super().__init__('quarks',index,('neutral',legs[0].lower(),legs[1].lower()))
        self.legs = legs
        self.identical = legs[0]==legs[1]
        self.sectors = 6 if self.identical else 8
        a,b,c,d = map(fks.mg_name,legs)
        self.command = f'{a} {b} > {c} {d} QED=2 QCD=2 [QED QCD]'
        self.name = ' '.join(legs[:2])+' -> '+' '.join(legs[2:])

    def verify_soft(self,text):
        checks = re.findall(r'Split-order\s+\d+: QCD:\s*(\d+); QED:\s*(\d+);\s*Soft test\s+(\d+) PASSED\.',text)
        expected = [(2*i,6-2*i,j) for i in range(4) for j in range(1,self.sectors+1)]
        if sorted(tuple(map(int,x)) for x in checks)!=expected:
            raise ValueError('Missing split-order soft checks')

    def verify_export(self,folder,proc,setting):
        cut = fks.measurement(self.legs,self.cut)
        if (folder/'Cards/tagged.f').read_text()!=cut:
            raise ValueError('Unexpected quark transfer measurement')
        fks.check_measurement(folder,cut)
        for key,value in dict(ptl=0.,etal=-1.,etaj=-1.,mll=0.,mll_sf=0.,drll=0.,drll_sf=0.).items():
            if float(setting(key))!=value:
                raise ValueError('Unexpected cut '+key)
        info = (proc/'fks_info.inc').read_text()
        if self.identical:
            maps = re.findall(r'FKS_J_FROM_I_D\(\d+, 5, JPOS\).*?/([^/]+)/',info)
            if len(maps)!=self.sectors or any(list(map(int,m.split(',')))!=[4,1,2,3,4] for m in maps):
                raise ValueError('Unexpected identical-quark radiation map')
        partners = [1,2,4] if self.identical else [1,2,3,4]
        denominator = 72 if self.identical else 36
        for k,expected in [('I',[5]*self.sectors),('J',partners*2)]:
            values = report.audit.match('DATA FKS_'+k+r'_D\s*/([^/]+)/',info)
            if list(map(int,values.split(',')))!=expected:
                raise ValueError('Unexpected FKS sectors')
        virtual, = proc.glob('V0_*')
        for path in [proc/'born.f',virtual/'loop_matrix.f',proc/'matrix_1.f',proc/'matrix_2.f']:
            groups = re.findall(r'(?mi)^\s+DATA IDEN(?:_VALUES)?\s*/([^/]+)/',path.read_text())
            if not groups or any(int(v)!=denominator for group in groups for v in group.split(',')):
                raise ValueError('Unexpected quark spin or color average in '+str(path))
        for i,key in [(1,'EXT_FFV1_'),(2,'EXT2_FFV1_')]:
            if (proc/f'matrix_{i}.f').read_text().count('CALL '+key)!=4:
                raise ValueError('Missing radiation poles')
        if 'function soft_dot(' not in (folder/'SubProcesses/fks_singular.f').read_text():
            raise ValueError('Missing stable soft contractions')
        if charge_soft.MARKER in (folder/'SubProcesses/fks_singular.f').read_text():
            charge_soft.check_formula(folder)
            def stable(root):
                fks.ew_isr.stable_soft(root)
                charge_soft.patch(root)
            self.stable_soft = stable
        if local(folder,self.legs) not in (folder/'SubProcesses/BinothLHA.f').read_text():
            raise ValueError('Different local variations')


def run(args,tasks):
    req = Request(args.index,tasks)
    def install(folder):
        NATIVE['insert_shift'](folder,4,local(folder,req.legs))
        charge_soft.check_formula(folder)
        charge_soft.patch(folder)
    NATIVE['integrate'](args,req.command,install)
    return report.audit.audit(Path.cwd(),req)


def execute(tasks,seed,description):
    import json
    parser = argparse.ArgumentParser(description=description)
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
    if args.list:
        for i in range(len(tasks)):
            r = Request(i,tasks)
            print(i,r.name,r.command,sep='\t')
    elif args.report:
        if not args.work or not args.hosts or not args.output:
            parser.error('Supply --work, --hosts, --output')
        report.run(args,[Request(i,tasks) for i in range(len(tasks))])
    elif args.audit:
        if args.index is None or not args.work:
            parser.error('Supply --index and --work')
        print(json.dumps(report.audit.audit(args.work.resolve(),Request(args.index,tasks))))
    else:
        if args.index is None or not args.work or not args.mg or not args.ufo:
            parser.error('Supply --index, --work, --mg, --ufo')
        if args.seed is None:
            args.seed = seed+args.index
        if min(args.grid,args.points,args.seed)<=0:
            parser.error('Settings must be positive')
        row = run(args,tasks)
        print(json.dumps(row),flush=True)
        Path('result.json').write_text(json.dumps(row,indent=2)+'\n')


if __name__=='__main__':
    execute(TASKS,842401,__doc__)
