"""Native MG5_aMC fixed-order check for inverse electroweak boson production.

MadLoop computes the inverse process directly. Only the independent local
on-shell variations are evaluated in the crossed two-body coordinates.
"""
import argparse
import json
from pathlib import Path
import re
import shutil
import sys

from annihilation import catalog, conjugate

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'native-neutral'))
import massive as fks
import quark_r2
import report

SPIN = {"W+":3, "W-":3, "A":2, "h":1, "Z":3}
TASKS = [(i,tuple(source),tuple(target),order)
         for i,(_,source,target) in catalog().items()
         for order in (("QCD","QED") if target[0] in fks.QUARKS else ("QED",))]


def denominator(legs):
    # This MG export also averages the inactive incident neutrino helicity.
    return (36 if legs[0].lower() in fks.QUARKS else 4)*(2 if legs[2]==legs[3] else 1)


def order_and_average(folder, legs):
    sub, = (folder/'SubProcesses').glob('P0_*')
    virtual, = sub.glob('V0_*')
    for path in [sub/'born.f',virtual/'loop_matrix.f']:
        values = re.findall(r'(?mi)^\s+DATA IDEN(?:_VALUES)?\s*/([^/]+)/',path.read_text())
        if not values or any(int(v)!=denominator(legs) for group in values for v in group.split(',')):
            raise ValueError('Unexpected Born or virtual denominator in '+str(path))
    return fks.ordering(folder,legs)


def shift(source,legs,order,slots):
    # Feed the boson slots to the independent two-body local term, then
    # replace the incident average and include MadFKS's Born Bose divisor.
    target = [legs[i-1] for i in slots]
    order_map = []
    for x in source:
        slot = target.index(conjugate(x))
        target[slot] = None
        order_map.append(str(slot+1))
    original = fks.ew.routine(source[2],source[0]+source[1],order)
    if original.count('os_ew_shift')!=2:
        raise ValueError('Unexpected on-shell variation')
    return original.replace('os_ew_shift','os_ew_pair')+f"""
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*8, parameter :: fac={SPIN[source[0]]*SPIN[source[1]]}d0/{denominator(legs)}d0
      call os_ew_pair(p(:,(/{','.join(order_map)}/)),mu2,bt,ct)
      bt=fac*bt
      ct=fac*ct
      end subroutine os_ew_shift
"""


class Request(report.Request):
    def __init__(self,index):
        self.mode,self.index,self.cut = 'annihilation',index,'veto'
        self.host_index,self.source,self.legs,self.order = TASKS[index]
        self.command = fks.command(self.legs,self.order)
        self.name = ' '.join(self.legs[:2])+' -> '+' '.join(self.legs[2:])
        self.factor = 2**sum(f.lower() in fks.NEUTRINOS for f in self.legs[:2])
        self.keep_born = self.order=='QCD' or self.legs[0] not in fks.QUARKS
        self.sectors = sum(self.radiates(x) for x in self.legs)
        self.emitters = sum(self.radiates(x) for x in self.legs[:2])
        self.vector_count = 1+self.legs.count("A")
        self.beam_map = fks.ew_isr.patch if self.emitters else None
        self.project_pair = fks.ew_isr.project_pair
        self.stable_soft = fks.ew_isr.stable_soft

    def verify_inputs(self,work,folder,banner,get):
        super().verify_inputs(work,folder,banner,get)
        if quark_r2.required(self.source,self.order):
            quark_r2.verify(work,folder,self.source)

    def verify_export(self,folder,proc,setting):
        slots = order_and_average(folder,self.legs)
        cut = (HERE/'annihilation-veto.f').read_text()
        if (folder/'Cards/tagged.f').read_text()!=cut:
            raise ValueError("Unexpected cuts")
        fks.check_measurement(folder,cut)
        for k,v in dict(ptl=0.,etal=-1.,etaj=-1.,mll=0.,mll_sf=0.,drll=0.,drll_sf=0.).items():
            if float(setting(k))!=v:
                raise ValueError("Unexpected cut "+k)
        if self.vector_count>1 and (self.vector_count>2 or self.order=="QED"):
            for key in ("lepphreco","quarkphreco"):
                if setting(key).lower() not in ("false",".false."):
                    raise ValueError("Unexpected recombination "+key)
        info = (proc/'fks_info.inc').read_text()
        emit = [i+1 for i,k in enumerate(slots) if self.radiates(self.legs[k-1])]
        for name,expected in [('I',[5]*self.sectors),('J',emit)]:
            values = report.audit.match('DATA FKS_'+name+r'_D\s*/([^/]+)/',info)
            if sorted(map(int,values.split(',')))!=expected:
                raise ValueError('Missing or extraneous FKS sectors')
        if 'function soft_dot(' not in (folder/'SubProcesses/fks_singular.f').read_text():
            raise ValueError('Missing mass-resolved soft contractions')
        if (proc/'matrix_1.f').read_text().count('CALL EXT_FFV1_')!=self.emitters*self.vector_count:
            raise ValueError('Missing stable radiation pole')
        if shift(self.source,self.legs,self.order,slots) not in (folder/'SubProcesses/BinothLHA.f').read_text():
            raise ValueError('Mismatched local variation')


def audit(req,work):
    row = report.audit.audit(work,req)
    row.update(index=req.index,spin_factor=req.factor,host_index=req.host_index)
    print(json.dumps(row),flush=True)
    (work/'result.json').write_text(json.dumps(row,indent=2)+'\n')


def no_recombination(folder):
    # No daughter is a fermion. Even with a zero recombination radius
    # MG 3.8.1 refuses multiple photons if either option remains on.
    card = folder/'Cards/run_card.dat'
    text = card.read_text()
    for key in ("lepphreco","quarkphreco"):
        text,n = re.subn(r"(?im)^[ \t]*\S+([ \t]*=[ \t]*"+key+r"\b)",r" False\1",text)
        if n!=1:
            raise ValueError("Missing recombination setting "+key)
    card.write_text(text)


def run(args):
    req = Request(args.index)
    folder = Path("ref"+str(req.index))
    ufo = args.ufo.resolve(strict=True)
    root = fks.native.prepare(args.mg.resolve(strict=True),args.work.resolve())
    dest = root/'models/loop_qcd_qed_sm'
    fks.native.mg.check(not dest.is_symlink(),'Use a private EW model')
    shutil.copytree(ufo,dest,dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns('__pycache__','*.pyc','*.pkl'))
    model = fks.ew.prepare_ew(root)
    if quark_r2.required(req.source,req.order):
        quark_r2.extend(root)
    fks.ew_isr.fixed_beams(root)
    fks.native.export(folder,req.command,model)
    slots = order_and_average(folder,req.legs)
    fks.native.mg.integration_settings(folder,args.seed,args.points)
    fks.ew.configure_ew(folder,req.source[2],''.join(req.source[:2]),req.order,
                        shift=lambda q,b:shift(req.source,req.legs,req.order,slots))
    fks.select_ew(folder,include_born=req.keep_born)
    fks.card_settings(folder,args.grid)
    if req.vector_count>1:
        no_recombination(folder)
    cut = (HERE/'annihilation-veto.f').read_text()
    (folder/'Cards/tagged.f').write_text(cut)
    fks.prepare_phase_space(folder,args.exponent,req.emitters,req.beam_map is not None,
                            multiplicity=req.vector_count)
    if req.beam_map:
        req.beam_map(folder,args.exponent)
    fks.native.mg.check(fks.native.mg.integrate(folder),'Native integration failed')
    fks.check_measurement(folder,cut)
    production = list((folder/'Events').glob('run_*/res_1.txt'))
    if len(production)!=1:
        raise ValueError("No unique native production. Inspect gensym.log and the integration log")
    print(production[0].read_text(),flush=True)
    audit(req,Path.cwd())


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
        for i,(host_index,source,legs,order) in enumerate(TASKS):
            print(i,host_index,' '.join(legs),order,fks.command(legs,order),sep='\t')
    elif args.report:
        if not args.work or not args.hosts or not args.output:
            p.error('--report requires --work, --hosts and --output')
        report.run(args,[Request(i) for i in range(len(TASKS))])
    elif args.audit and args.index is not None and args.work:
        audit(Request(args.index),args.work.resolve())
    else:
        if args.index is None or not args.work or not args.ufo or not args.mg:
            p.error('Supply --index, --work, --mg, --ufo')
        if args.seed is None:
            args.seed=427103+args.index
        if min(args.grid,args.points,args.seed)<=0:
            p.error('Provide positive settings')
        run(args)
