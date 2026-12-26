#!/usr/bin/env python3
"""Native MadFKS for physical W scattering with a massive photon emitter."""
import argparse
import importlib.util
import json
from pathlib import Path
import re
import shutil
import sys

from w_channels import channels, process
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
spec=importlib.util.spec_from_file_location('annihilation_fks',HERE.parent/'annihilation-fks.py')
ann=importlib.util.module_from_spec(spec)
spec.loader.exec_module(ann)
fks,report=ann.fks,ann.report
TASKS=list(channels())


def denominator(legs):
    return ann.SPIN[legs[0]]*ann.SPIN[legs[1]]*(1+(legs[2]==legs[3]))


def native_order(folder,legs):
    sub,=(folder/'SubProcesses').glob('P0_*')
    virt,=sub.glob('V0_*')
    for path in (sub/'born.f',virt/'loop_matrix.f'):
        values=re.findall(r'(?mi)^\s+DATA IDEN(?:_VALUES)?\s*/([^/]+)/',path.read_text())
        if not values or any(int(v)!=denominator(legs) for group in values for v in group.split(',')):
            raise ValueError('Wrong Born or virtual spin/symmetry divisor in '+str(path))
    return fks.ordering(folder,legs)


def shift(legs,ordering):
    """Cross only the independent model-1 local subtraction, prior to the pole test."""
    _,key,slots=process(legs)
    source=fks.ew.routine('W+','W+W-' if key=='WWWW' else key[:2])
    physical=[ordering.index(i+1)+1 for i in slots]
    if sorted(physical)!=[1,2,3,4]:
        raise ValueError('Incorrect physical slots for W counterterms')
    frame=(HERE/'w-frame.f').read_text().replace('@SLOTS@',','.join(map(str,physical)))
    start=source.index('      pa=real(p(:,1),16)')
    end=source.index('      tree=0',start)
    source=source[:start]+frame+source[end:]
    for old,new in (('factor=1._16/(na*nb)',f'factor=1._16/{denominator(legs)}'),
                    ('merge(k,pout,i.le.2)','merge(k,pout,slot(i).le.2)'),
                    ('merge(1._16,c,i.le.2)','merge(1._16,c,slot(i).le.2)'),
                    ('i.eq.1.or.i.eq.4','slot(i).eq.1.or.slot(i).eq.4'),
                    ('if(i.gt.2)a(3,i)','if(slot(i).gt.2)a(3,i)')):
        if source.count(old)!=1:
            raise ValueError('Unexpected counterterm interface at '+old)
        source=source.replace(old,new)
    return source


def emitter_groups(legs, radiates):
    """Keep the beams distinct and group identical final-state emitters."""
    groups={}
    for j,particle in enumerate(legs,1):
        if radiates(particle):
            groups.setdefault(j if j<=2 else particle,set()).add(j)
    return list(groups.values())


def verify_sectors(info,groups):
    """Each FKS representative must retain the full list of photon partners."""
    def numbers(text):
        return [int(value) for value in text.split(',')]

    sectors=len(groups)
    emitted=numbers(report.audit.match(r'DATA FKS_I_D\s*/([^/]+)/',info))
    sisters=numbers(report.audit.match(r'DATA FKS_J_D\s*/([^/]+)/',info))
    if (emitted!=[5]*sectors or len(sisters)!=sectors or
            any(sum(j in group for j in sisters)!=1 for group in groups)):
        raise ValueError('Missing or extraneous photon emission sector')

    # A representative for a pair of identical final particles can be
    # either member. Its radiation partition must still see both.
    emitters=sorted(j for group in groups for j in group)
    records=re.findall(r'DATA\s*\(FKS_J_FROM_I_D\(\s*(\d+),\s*5,\s*JPOS\),'
                       r'\s*JPOS\s*=\s*0,\s*(\d+)\)\s*/([^/]+)/',info,re.I)
    if sorted(int(k) for k,_,_ in records)!=list(range(1,sectors+1)):
        raise ValueError('Missing or duplicate photon partner record')
    for _,upper,text in records:
        count,*partners=numbers(text)
        if int(upper)!=len(emitters) or count!=len(emitters) or sorted(partners)!=emitters:
            raise ValueError('Incorrect photon partners in the radiation partition')


class Request(report.Request):
    def __init__(self,index):
        super().__init__('massive',index,(TASKS[index],'veto','QED'))
        self.sectors=len(emitter_groups(self.legs,self.radiates))
        if any(self.radiates(x) for x in self.legs[:2]):
            self.beam_map=fks.ew_isr.patch

    def verify_export(self,folder,proc,setting):
        slots=native_order(folder,self.legs)
        cut=(HERE.parent/'annihilation-veto.f').read_text()
        if (folder/'Cards/tagged.f').read_text()!=cut:
            raise ValueError('Different W measurement')
        fks.check_measurement(folder,cut)
        for k,v in dict(ptl=0.,etal=-1.,etaj=-1.,mll=0.,mll_sf=0.,drll=0.,drll_sf=0.).items():
            if float(setting(k))!=v:
                raise ValueError('Unexpected cut '+k)
        if 'A' in self.legs[2:]:
            for key in ('lepphreco','quarkphreco'):
                if setting(key).lower() not in ('false','.false.'):
                    raise ValueError('Unexpected recombination '+key)
        info=(proc/'fks_info.inc').read_text()
        ordered=tuple(self.legs[k-1] for k in slots)
        verify_sectors(info,emitter_groups(ordered,self.radiates))
        configs=report.audit.match(r'PARAMETER\s*\(FKS_CONFIGS\s*=\s*(\d+)\)',
                                   (proc/'nFKSconfigs.inc').read_text())
        if int(configs)!=self.sectors:
            raise ValueError('Incorrect photon sector count')
        if shift(self.legs,slots) not in (folder/'SubProcesses/BinothLHA.f').read_text():
            raise ValueError('Wrong W variation in independent reference')


def run(args):
    req=Request(args.index)
    folder=Path('ref'+str(req.index))
    ufo=args.ufo.resolve(strict=True)
    root=fks.native.prepare(args.mg.resolve(strict=True),args.work.resolve())
    dest=root/'models/loop_qcd_qed_sm'
    fks.native.mg.check(not dest.is_symlink(),'Use a private electroweak model')
    shutil.copytree(ufo,dest,dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns('__pycache__','*.pyc','*.pkl'))
    model=fks.ew.prepare_ew(root)
    fks.ew_isr.fixed_beams(root)
    fks.native.export(folder,req.command,model)
    slots=native_order(folder,req.legs)
    fks.native.mg.integration_settings(folder,args.seed,args.points)
    fks.ew.configure_ew(folder,'W+','W+W-',shift=lambda q,b:shift(req.legs,slots))
    fks.select_ew(folder,include_born=True)
    fks.card_settings(folder,args.grid)
    if 'A' in req.legs[2:]:
        ann.no_recombination(folder)
    source=(HERE.parent/'annihilation-veto.f').read_text()
    (folder/'Cards/tagged.f').write_text(source)
    # The stable massive-fermion splitting patch is inapplicable to W lines.
    fks.prepare_phase_space(folder,args.exponent,emitters=0)
    if req.beam_map:
        req.beam_map(folder,args.exponent)
    fks.native.mg.check(fks.native.mg.integrate(folder),'Native W integration failed')
    fks.check_measurement(folder,source)
    row=report.audit.audit(Path.cwd(),req)
    print(json.dumps(row),flush=True)
    (Path.cwd()/'result.json').write_text(json.dumps(row,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--list',action='store_true')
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
        for i in range(len(TASKS)):
            print(i,Request(i).command)
    elif args.report:
        if not args.work or not args.hosts or not args.output:
            p.error('--report requires --work, --hosts and --output')
        report.run(args,[Request(i) for i in range(len(TASKS))])
    else:
        if args.index is None or not args.work or not args.ufo or not args.mg:
            p.error('Supply --index, --work, --mg, --ufo')
        if args.seed is None:
            args.seed=438961+args.index
        if min(args.grid,args.points,args.seed)<=0:
            p.error('Use positive settings')
        run(args)
