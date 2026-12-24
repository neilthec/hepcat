#!/usr/bin/env python3
"""Direct native MadFKS integration for boson-fermion Compton scattering."""
import argparse
import json
from pathlib import Path
import re
import shutil
import compton_ct
import vector_soft
from compton_ct import HERE,fks,quark_r2,report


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
    states = 2 if legs[0]=='G' else 3 if legs[0].startswith('W') else len(fks.ew.SPINS[legs[0]])
    average = 2*states*(3 if legs[1].lower() in fks.QUARKS else 1)
    if legs[0]=='G':
        average *= 8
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
    def __init__(self,index,inventory=compton_ct):
        self.mode,self.index,self.cut = 'compton',index,'veto'
        self.legs,self.order = inventory.TASKS[index]
        self.shift = inventory.variation
        self.source = inventory.source(self.legs)
        self.gluon = self.legs[0]=='G'
        if self.gluon:
            from gluon_fks import command
        else:
            command = fks.command
        self.command = command(self.legs,self.order)
        self.name = ' '.join(self.legs[:2])+' -> '+' '.join(self.legs[2:])
        self.keep_born = self.order==('QCD' if self.gluon else 'QED')
        self.sectors = sum(self.radiates(x) for x in self.legs)
        self.beam_map = fks.ew_isr.patch if any(self.radiates(x) for x in self.legs[:2]) else None
        if self.gluon and self.order=='QCD':
            self.beam_map = inventory.mixed_beams
        self.factor = 2 if self.legs[1].lower() in fks.NEUTRINOS else 1
        self.fermions = sum(x.lower() in report.ALL and self.radiates(x) for x in self.legs)
        self.vectors = 1+int(self.legs[2]=='A')
        self.gluon_pole = self.gluon and self.order=='QCD'
        self.vector_pairs = (sum(x.startswith('W') for x in self.legs)*self.vectors
                             if self.order=='QED' else int(self.gluon_pole))
        self.project_pair = fks.ew_isr.project_pair
        self.stable_soft = fks.ew_isr.stable_soft

    def verify_inputs(self,work,folder,banner,get):
        super().verify_inputs(work,folder,banner,get)
        if quark_r2.required(self.source,self.order):
            quark_r2.verify(work,folder,self.source)
        if self.gluon:
            alpha = get('alpha_s value used for the virtuals is (for the first PS point):')
            if abs(alpha/report.ALPHA_S-1)>1e-8:
                raise ValueError('Inconsistent gluon coupling')
            body = (folder/'SubProcesses/BinothLHA.f').read_text()
            n = 4 if self.order=='QCD' else 2
            if 'os_tree=os_tree*(g/1.117d0)**2' not in body or f'os_ct=os_ct*(g/1.117d0)**{n}' not in body:
                raise ValueError('Missing gluon powers')
            if self.order=='QCD':
                proc, = (folder/'SubProcesses').glob('P0_*')
                text = (proc/'test_ME.log').read_text()
                passed = re.findall(r'Sum of all orders:\s+Collinear test\s+(\d+) PASSED\.',text)
                if passed!=['1'] or 'FAILED.' in text:
                    raise ValueError('Failed gluon collinear limit')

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
        if (proc/'matrix_1.f').read_text().count('CALL EXT_FFV1_')!=self.fermions*self.vectors:
            raise ValueError('Missing stable radiation pole')
        if self.vector_pairs:
            vector_soft.verify(folder,self.vector_pairs,self.gluon_pole)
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
    if quark_r2.required(req.source,req.order):
        quark_r2.extend(root)
    fks.ew_isr.fixed_beams(root)
    fks.native.export(folder,req.command,model)
    slots = ordering(folder,req.legs,req.order)
    fks.native.mg.integration_settings(folder,args.seed,args.points)
    if req.gluon:
        import g_ct
        g_ct.configure(folder,req.legs,req.order,slots[2])
    else:
        fks.ew.configure_ew(folder,req.legs[2],req.legs[0],req.order,
                            shift=lambda q,beam:req.shift(req.legs,req.order,slots[2]))
    fks.select_ew(folder,include_born=req.keep_born)
    fks.card_settings(folder,args.grid)
    if req.vectors>1:
        disable_recombination(folder)
    cut = cuts(req.legs)
    (folder/'Cards/tagged.f').write_text(cut)
    fks.prepare_phase_space(folder,args.exponent,req.fermions,req.beam_map is not None,
                            multiplicity=req.vectors)
    if req.vector_pairs:
        vector_soft.stable(folder,req.vector_pairs,req.gluon_pole)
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
    select = parser.add_mutually_exclusive_group()
    select.add_argument('--gluon',action='store_true',help='Use incident-gluon channels')
    select.add_argument('--charged',action='store_true',help='Use the W crossing inventory')
    parser.add_argument('--channels',action='store_true')
    parser.add_argument('--list',action='store_true')
    parser.add_argument('--report',action='store_true')
    parser.add_argument('--audit',action='store_true')
    parser.add_argument('--hosts',nargs='+',type=Path)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--require-complete',action='store_true')
    parser.add_argument('--index',type=int)
    for flag in ('mg','ufo','work'):
        parser.add_argument('--'+flag,type=Path)
    parser.add_argument('--points',type=int,default=32768)
    parser.add_argument('--grid',type=int,default=2048)
    parser.add_argument('--exponent',type=int,choices=(12,13,14),default=13)
    parser.add_argument('--seed',type=int)
    args = parser.parse_args()
    if args.gluon:
        import g_ct as inventory
    elif args.charged:
        import w_ct as inventory
    else:
        import compton_ct as inventory
    if args.index is not None and not 0<=args.index<len(inventory.TASKS):
        parser.error('Index outside selected Compton inventory')
    if args.channels:
        for i,(a,b,c,d) in enumerate(inventory.CASES):
            print(i,a,b,'->',c,d)
    elif args.list:
        for i in range(len(inventory.TASKS)):
            r = Request(i,inventory)
            print(i,r.name,r.order,r.command,sep='\t')
    elif args.report:
        if not args.work or not args.hosts or not args.output:
            parser.error('Supply --work, --hosts, --output')
        report.run(args,[Request(i,inventory) for i in range(len(inventory.TASKS))])
    elif args.audit:
        if args.index is None or not args.work:
            parser.error('Supply --index and --work')
        print(json.dumps(report.audit.audit(args.work.resolve(),Request(args.index,inventory))))
    else:
        if args.index is None or not args.work or not args.mg or not args.ufo:
            parser.error('Supply --index, --work, --mg, --ufo')
        if args.seed is None:
            args.seed = (914201 if args.gluon else 977241 if args.charged else 886241)+args.index
        if min(args.grid,args.points,args.seed)<=0:
            parser.error('Settings must be positive')
        run(args,Request(args.index,inventory))
