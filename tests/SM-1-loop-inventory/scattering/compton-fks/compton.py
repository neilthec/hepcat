#!/usr/bin/env python3
"""Direct native MadFKS integration for neutral Compton scattering."""
import argparse
import json
from pathlib import Path
import re
import shutil
from compton_ct import CASES,HERE,TASKS,fks,quark_r2,report,variation


def cuts(legs):
    return (HERE/'compton-veto.f').read_text().replace('@PHOTONS@',str(int(legs[2]=='A')))


def disable_recombination(folder):
    # Both photon assignments are included by MG. Test both energies
    # without reassigning the hard photon to a nearby charged fermion.
    card = folder/'Cards/run_card.dat'
    text = card.read_text()
    for key in ('lepphreco','quarkphreco'):
        text,n = re.subn(r'(?im)^[ \t]*\S+([ \t]*=[ \t]*'+key+r'\b)',r' False\1',text)
        if n!=1:
            raise ValueError('Missing recombination setting '+key)
    card.write_text(text)


def ordering(folder,legs,order):
    average = 2*len(fks.ew.SPINS[legs[0]])*(3 if legs[1].lower() in fks.QUARKS else 1)
    proc, = (folder/'SubProcesses').glob('P0_*')
    virt, = proc.glob('V0_*')
    # Native real emission integrates both identical-photon assignments.
    # The one-hard-tag veto therefore requires exactly one real 1/2!.
    real = average*(2 if legs[2]=='A' and order=='QED' else 1)
    for path,denom in [(proc/'born.f',average),(virt/'loop_matrix.f',average),
                       (proc/'matrix_1.f',real)]:
        values = re.findall(r'(?mi)^\s+DATA IDEN(?:_VALUES)?\s*/([^/]+)/',path.read_text())
        if not values or any(int(v)!=denom for group in values for v in group.split(',')):
            raise ValueError('Unexpected spin, color or Bose divisor in '+str(path))
    return fks.ordering(folder,legs)


class Request(report.Request):
    def __init__(self,index):
        self.mode,self.index,self.cut = 'compton',index,'veto'
        self.legs,self.order = TASKS[index]
        self.command = fks.command(self.legs,self.order)
        self.name = ' '.join(self.legs[:2])+' -> '+' '.join(self.legs[2:])
        self.keep_born = self.order=='QED'
        self.sectors = sum(self.radiates(x) for x in self.legs)
        self.beam_map = fks.ew_isr.patch if any(self.radiates(x) for x in self.legs[:2]) else None
        self.factor = 1
        self.vectors = 1+int(self.legs[2]=='A')
        a,x,b,_ = self.legs
        self.source = (a,b,x.lower(),x.upper())
        self.project_pair = fks.ew_isr.project_pair
        self.stable_soft = fks.ew_isr.stable_soft

    def verify_inputs(self,work,folder,banner,get):
        super().verify_inputs(work,folder,banner,get)
        if quark_r2.required(self.source,self.order):
            quark_r2.verify(work,folder,self.source)

    def verify_export(self,folder,proc,setting):
        slots = ordering(folder,self.legs,self.order)
        cut = cuts(self.legs)
        if (folder/'Cards/tagged.f').read_text()!=cut:
            raise ValueError('Unexpected Compton cuts')
        fks.check_measurement(folder,cut)
        for k,v in dict(ptl=0.,etal=-1.,etaj=-1.,mll=0.,mll_sf=0.,drll=0.,drll_sf=0.).items():
            if float(setting(k))!=v:
                raise ValueError('Unexpected cut '+k)
        if self.vectors>1 and self.order=='QED':
            for key in ('lepphreco','quarkphreco'):
                if setting(key).lower() not in ('false','.false.'):
                    raise ValueError('Unexpected recombination '+key)
        info = (proc/'fks_info.inc').read_text()
        emit = [i for i,k in enumerate(slots,1) if self.radiates(self.legs[k-1])]
        for name,expected in [('I',[5]*self.sectors),('J',emit)]:
            values = report.audit.match('DATA FKS_'+name+r'_D\s*/([^/]+)/',info)
            if sorted(map(int,values.split(',')))!=expected:
                raise ValueError('Missing or extraneous FKS sectors')
        if (proc/'matrix_1.f').read_text().count('CALL EXT_FFV1_')!=self.sectors*self.vectors:
            raise ValueError('Missing stable radiation pole')
        if 'function soft_dot(' not in (folder/'SubProcesses/fks_singular.f').read_text():
            raise ValueError('Missing resolved soft terms')
        if variation(self.legs,self.order,slots[2]) not in (folder/'SubProcesses/BinothLHA.f').read_text():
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
    if quark_r2.required(req.source,req.order):
        quark_r2.extend(root)
    fks.ew_isr.fixed_beams(root)
    fks.native.export(folder,req.command,model)
    slots = ordering(folder,req.legs,req.order)
    fks.native.mg.integration_settings(folder,args.seed,args.points)
    fks.ew.configure_ew(folder,req.legs[2],req.legs[0],req.order,
                        shift=lambda q,beam:variation(req.legs,req.order,slots[2]))
    fks.select_ew(folder,include_born=req.keep_born)
    fks.card_settings(folder,args.grid)
    if req.vectors>1:
        disable_recombination(folder)
    cut = cuts(req.legs)
    (folder/'Cards/tagged.f').write_text(cut)
    fks.prepare_phase_space(folder,args.exponent,req.sectors,req.beam_map is not None,
                            multiplicity=req.vectors)
    if req.beam_map:
        req.beam_map(folder,args.exponent)
    fks.native.mg.check(fks.native.mg.integrate(folder),'Native integration failed')
    fks.check_measurement(folder,cut)
    production, = (folder/'Events').glob('run_*/res_1.txt')
    print(production.read_text(),flush=True)
    row = report.audit.audit(Path.cwd(),req)
    print(json.dumps(row),flush=True)
    Path('result.json').write_text(json.dumps(row,indent=2)+'\n')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--channels',action='store_true')
    parser.add_argument('--list',action='store_true')
    parser.add_argument('--report',action='store_true')
    parser.add_argument('--audit',action='store_true')
    parser.add_argument('--hosts',nargs='+',type=Path)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--require-complete',action='store_true')
    parser.add_argument('--index',type=int,choices=range(len(TASKS)))
    for flag in ('mg','ufo','work'):
        parser.add_argument('--'+flag,type=Path)
    parser.add_argument('--points',type=int,default=32768)
    parser.add_argument('--grid',type=int,default=2048)
    parser.add_argument('--exponent',type=int,choices=(12,13,14),default=13)
    parser.add_argument('--seed',type=int)
    args = parser.parse_args()
    if args.channels:
        for i,(a,b,c,d) in enumerate(CASES):
            print(i,a,b,'->',c,d)
    elif args.list:
        for i in range(len(TASKS)):
            r = Request(i)
            print(i,r.name,r.order,r.command,sep='\t')
    elif args.report:
        if not args.work or not args.hosts or not args.output:
            parser.error('Supply --work, --hosts, --output')
        report.run(args,[Request(i) for i in range(len(TASKS))])
    elif args.audit:
        if args.index is None or not args.work:
            parser.error('Supply --index and --work')
        print(json.dumps(report.audit.audit(args.work.resolve(),Request(args.index))))
    else:
        if args.index is None or not args.work or not args.mg or not args.ufo:
            parser.error('Supply --index, --work, --mg, --ufo')
        if args.seed is None:
            args.seed = 886241+args.index
        if min(args.grid,args.points,args.seed)<=0:
            parser.error('Settings must be positive')
        run(args,Request(args.index))
