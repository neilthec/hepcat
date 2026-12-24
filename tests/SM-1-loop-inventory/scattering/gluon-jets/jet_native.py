#!/usr/bin/env python3
"""Independent native MadFKS jet coefficients from massive quarks and fixed beams."""
import argparse
import json
from math import factorial
from pathlib import Path
import re
import shutil

import jet_ct as ct
from compton_ct import fks,quark_r2,report
from compton import disable_recombination
import vector_soft


def transfer_gap(legs):
    return any(x in ('W+','W-','Z','h') for x in legs)


def cuts(legs):
    tag = not ct.ORDER['annihilation'](legs)
    nj = 2 if tag else legs[2:].count('G')
    gap = '-100d0' if transfer_gap(legs) else ''
    text = (ct.HERE/'tags.f').read_text().replace('@GAP@',gap)
    return text.replace('@PHOTONS@',str(legs[2:].count('A'))).replace(
        '@JETS@',str(nj)).replace('@TAGQUARK@','.true.' if tag else '.false.')


def ordering(folder,legs,order):
    proc, = (folder/'SubProcesses').glob('P0_*')
    virt, = proc.glob('V0_*')
    real, = proc.glob('matrix_[0-9]*.f')
    # Check the native final particles, including Bose symmetry when
    # the radiated particle is identical to a Born tag.
    final = list(legs[2:])+['G' if order=='QCD' else 'A']
    states = re.findall(r'Process:\s*(\S+) (\S+) > (\S+) (\S+) (\S+) ',real.read_text())
    for state in states:
        if (list(state[:2])!=list(map(fks.mg_name,legs[:2])) or
                sorted(state[2:])!=sorted(map(fks.mg_name,final))):
            raise ValueError('Unexpected real species '+repr(state))
    if not states:
        raise ValueError('Missing native real process')
    denominator = ct.divisor(legs)
    rad = ct.ORDER['initial'](legs)*ct.ORDER['colors'](legs)
    rad *= factorial(final.count('A'))*factorial(final.count('G'))
    for path,expected in [(proc/'born.f',denominator),(virt/'loop_matrix.f',denominator),(real,rad)]:
        values = re.findall(r'(?mi)^\s+DATA IDEN(?:_VALUES)?\s*/([^/]+)/',path.read_text())
        if not values or any(int(v)!=expected for group in values for v in group.split(',')):
            raise ValueError(f'Unexpected spin/color or Bose divisor in {path}: {values} vs {expected}')
    return fks.ordering(folder,legs)


class Request(report.Request):
    def __init__(self,index):
        self.mode,self.index,self.cut = 'jets',index,'jets'
        self.legs,self.order = ct.TASKS[index]
        self.source = ct.source(self.legs)
        self.name = ' '.join(self.legs[:2])+' -> '+' '.join(self.legs[2:])
        a,b,c,d = map(fks.mg_name,self.legs)
        count = self.legs.count('G')
        self.command = f'{a} {b} > {c} {d} QED={2-count} QCD={count} [{self.order}]'
        self.keep_born = self.order=='QCD'
        # Identical gluon sisters share one native soft/collinear
        # sector, whose full list of color-linked legs remains intact.
        self.twins = self.legs[2:]==('G','G') and self.order=='QCD'
        self.sectors = sum(self.radiates(x) for x in self.legs)-int(self.twins)
        self.factor = 1
        self.vectors = 1+sum(x in ('A','G') for x in self.legs[2:])
        self.beam_map = (ct.g_ct.mixed_beams if a=='g' and self.keep_born else fks.ew_isr.patch)
        self.stable_soft = fks.ew_isr.stable_soft
        self.project_pair = fks.ew_isr.project_pair
        self.pairs = count*(count+1)//2 if self.order=='QCD' else 0
        self.charged = any(x.startswith('W') for x in self.legs) and self.order=='QED'

    def verify_host(self,data):
        if not (data.get('final_gluon') is True and data.get('tag_pt_GeV')==10 and
                data.get('jet_radius')==.4 and data.get('provider')=='gluon_quark' and
                0 < data['collinear_slicing'] < .05*data['soft_slicing'] < .005):
            raise ValueError('Missing or different exclusive gluon jet measurement')
        gap = transfer_gap(self.legs)
        if gap and data.get('minimum_transfer_GeV')!=10:
            raise ValueError('Missing or different spacelike transfer cut')
        return dict(soft_slicing=data['soft_slicing'],collinear_slicing=data['collinear_slicing'],
                    minimum_transfer_GeV=(10 if gap else ''))

    def powers(self):
        n = 2*self.legs.count('G')
        k = n+2 if self.order=='QCD' else n
        return f"""
      os_tree=os_tree*(g/1.117d0)**{n}
      os_ct=os_ct*(g/1.117d0)**{k}"""

    def configure(self,folder,first):
        a,b,q,_ = self.source
        fks.ew._massive.configure_ew(folder,q,a+b,
            shift=lambda *_:ct.variation(self.legs,self.order,first))
        fks.ew.configure_strong(folder)
        path = folder/'SubProcesses/BinothLHA.f'
        key = '      call os_ew_shift(p,qes2,os_tree,os_ct)'
        text = path.read_text()
        if text.count(key)!=1 or float(ct.gluon_ct.op.GS)!=1.117:
            raise ValueError('Unexpected strong coupling convention')
        path.write_text(text.replace(key,key+self.powers()))

    def verify_inputs(self,work,folder,banner,get):
        super().verify_inputs(work,folder,banner,get)
        if quark_r2.required(self.source,self.order):
            quark_r2.verify(work,folder,self.source)
        alpha = get('alpha_s value used for the virtuals is (for the first PS point):')
        if abs(alpha/report.ALPHA_S-1)>1e-8:
            raise ValueError('Inconsistent gluon coupling')

    def verify_export(self,folder,proc,setting):
        slots = ordering(folder,self.legs,self.order)
        cut = cuts(self.legs)
        if (folder/'Cards/tagged.f').read_text()!=cut:
            raise ValueError('Unexpected jet cuts')
        fks.check_measurement(folder,cut)
        for k,v in dict(ptl=0.,etal=-1.,etaj=-1.,mll=0.,mll_sf=0.,drll=0.,drll_sf=0.).items():
            if float(setting(k))!=v:
                raise ValueError('Unexpected cut '+k)
        for key in ('lepphreco','quarkphreco'):
            if setting(key).lower() not in ('false','.false.'):
                raise ValueError('Unexpected recombination '+key)
        info = (proc/'fks_info.inc').read_text()
        emit = [i for i,k in enumerate(slots,1) if self.radiates(self.legs[k-1])]
        if self.twins:
            maps = re.findall(r'FKS_J_FROM_I_D\(\d+, 5, JPOS\).*?/([^/]+)/',info)
            if len(maps)!=self.sectors or any(list(map(int,m.split(',')))!=[4,1,2,3,4] for m in maps):
                raise ValueError('Incomplete identical gluon sister map')
            emit.remove(3)
        for name,expected in [('I',[5]*self.sectors),('J',emit)]:
            values = report.audit.match('DATA FKS_'+name+r'_D\s*/([^/]+)/',info)
            if sorted(map(int,values.split(',')))!=expected:
                raise ValueError('Missing or extraneous FKS sectors')
        if (proc/'matrix_1.f').read_text().count('CALL EXT_FFV1_')!=2*self.vectors:
            raise ValueError('Missing stable external poles')
        if self.charged:
            vector_soft.verify(folder,1,False)
        if self.pairs:
            vector_soft.verify(folder,self.pairs,True)
        if 'function soft_dot(' not in (folder/'SubProcesses/fks_singular.f').read_text():
            raise ValueError('Missing resolved soft terms')
        source = (folder/'SubProcesses/BinothLHA.f').read_text()
        if ct.variation(self.legs,self.order,slots[2]) not in source or self.powers() not in source:
            raise ValueError('Different local variation')
        if self.order=='QCD':
            text = (proc/'test_ME.log').read_text()
            passed = re.findall(r'Sum of all orders:\s+Collinear test\s+(\d+) PASSED\.',text)
            expected = [str(i) for i,j in enumerate(emit,1) if self.legs[slots[j-1]-1]=='G']
            if passed!=expected or 'FAILED.' in text:
                raise ValueError('Failed gluon collinear limit')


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
    req.configure(folder,slots[2])
    fks.select_ew(folder,include_born=req.keep_born)
    fks.card_settings(folder,args.grid)
    disable_recombination(folder)
    cut = cuts(req.legs)
    (folder/'Cards/tagged.f').write_text(cut)
    measurement = dict(process=req.name,jet_radius=.4,tag_pt_GeV=10,abs_cos_max=.8,
                       hard_photon_GeV=10,
                       minimum_transfer_GeV=10 if transfer_gap(req.legs) else None,
                       ew_transfer_limit_GeV2=-100 if transfer_gap(req.legs) else None)
    Path('measurement.json').write_text(json.dumps(measurement,indent=2)+'\n')
    fks.prepare_phase_space(folder,args.exponent,2,True,multiplicity=req.vectors)
    if req.charged:
        vector_soft.stable(folder,1,False)
    if req.pairs:
        vector_soft.stable(folder,req.pairs,True,all_gluon_pairs=True)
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
    parser.add_argument('--list',action='store_true')
    parser.add_argument('--report',action='store_true')
    parser.add_argument('--audit',action='store_true')
    parser.add_argument('--hosts',nargs='+',type=Path)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--require-complete',action='store_true')
    parser.add_argument('--index',type=int,choices=range(len(ct.TASKS)))
    for flag in ('mg','ufo','work'):
        parser.add_argument('--'+flag,type=Path)
    parser.add_argument('--points',type=int,default=32768)
    parser.add_argument('--grid',type=int,default=2048)
    parser.add_argument('--exponent',type=int,choices=(12,13,14),default=13)
    parser.add_argument('--seed',type=int)
    args = parser.parse_args()
    if args.list:
        for i in range(len(ct.TASKS)):
            r = Request(i)
            print(i,r.name,r.order,r.command,sep='\t')
    elif args.report:
        if not args.work or not args.hosts or not args.output:
            parser.error('Supply --work, --hosts, --output')
        report.run(args,[Request(i) for i in range(len(ct.TASKS))])
    elif args.audit:
        if args.index is None or not args.work:
            parser.error('Supply --index and --work')
        print(json.dumps(report.audit.audit(args.work.resolve(),Request(args.index))))
    else:
        if args.index is None or not args.work or not args.mg or not args.ufo:
            parser.error('Supply --index, --work, --mg, --ufo')
        if args.seed is None:
            args.seed = 836281+args.index
        if min(args.grid,args.points,args.seed)<=0:
            parser.error('Settings must be positive')
        run(args,Request(args.index))
