#!/usr/bin/env python3
"""Native MadFKS calculations for an EW Born order with massive radiators."""
import argparse
from pathlib import Path
import re
import shutil
import sys

from integrate import (HERE, LEPTON, QUARKS, BEAMS, card_settings, check_measurement,
                       ew, native, prepare_phase_space, select_ew)
sys.path.insert(0, str(HERE.parent/'scattering'))
import inclusive
import ew_isr

NEUTRINOS = {'ne':'ve', 'nm':'vm', 'nl':'vt'}
PARTNERS = dict(zip(('u', 'c', 't', *NEUTRINOS), ('d', 's', 'b', *LEPTON)))


def reactions():
    for _, a, b in inclusive.cases():
        yield (a, a.capitalize(), b, b.upper()), 'inclusive'
    for q in (*QUARKS, *LEPTON, *NEUTRINOS):
        yield ('W+', 'W-', q, q.capitalize()), 'veto'
    for other in 'AZh':
        for a, b in PARTNERS.items():
            yield ('W+', other, a, b.upper()), 'veto'
            yield ('W-', other, a.capitalize(), b), 'veto'
    for a,b in [*BEAMS, ('W+','W-')]:
        yield (a, b, 'W+', 'W-'), 'veto'


TASKS = [(legs, cut, order) for legs,cut in reactions() for order in
         (('QCD', 'QED') if cut=='veto' and legs[2].lower() in QUARKS else ('QED',))]


# Preserve the indices and seeds of existing independent weak surveys.
TASKS.extend((legs,cut,"QCD") for legs,cut in reactions()
             if cut=="inclusive" and legs[2].lower() in QUARKS)


def mg_name(p):
    if p in ('A','Z','h','W+','W-','G'):
        return 'g' if p=='G' else p.lower()
    f = p.lower()
    if f in LEPTON:
        return LEPTON[f] + ('-' if p==f else '+')
    if f in NEUTRINOS or f in QUARKS:
        return NEUTRINOS.get(f, f)+('' if p==f else '~')
    raise ValueError('Unknown species '+p)


def command(legs, order):
    a,b,c,d = map(mg_name, legs)
    return f'{a} {b} > {c} {d} QED=2 QCD=0 [{order}]'


def measurement(legs, cut, order='QED'):
    if cut=='veto':
        return (HERE/'veto.f').read_text()
    if cut!='inclusive':
        raise ValueError('Unknown cut')
    minimum = '0D0' if legs[0] in NEUTRINOS else '400D0'
    src=(HERE/'inclusive.f').read_text().replace('@MINIMUM@', minimum)
    return src.replace("ipdg(i).eq.22","ipdg(i).eq.21") if order=="QCD" else src


def ordering(folder, legs):
    """Requested slot for each MadGraph leg. The cut treats both tags symmetrically."""
    names = [mg_name(x) for x in legs]
    sub, = (folder/'SubProcesses').glob('P0_*')
    virt, = sub.glob('V0_*')
    slots = set()
    for source in (sub/'born.f', sub/'matrix_1.f', virt/'loop_matrix.f'):
        match = re.search(r'Process:\s*(\S+) (\S+) > (\S+) (\S+) ', source.read_text())
        found = list(match.groups()) if match else []
        if found == names:
            slots.add((1,2,3,4))
        elif found == names[:2]+names[2:][::-1]:
            slots.add((1,2,4,3))
        else:
            raise ValueError('Unexpected species in '+str(source))
    if len(slots) != 1:
        raise ValueError('Inconsistent native Born, virtual and real order')
    return slots.pop()


def align_counterterm(folder, legs):
    if ordering(folder, legs) == (1,2,4,3):
        path = folder/'SubProcesses/BinothLHA.f'
        text = path.read_text()
        call = '      call os_ew_shift(p,qes2,os_tree,os_ct)'
        if text.count(call) != 1:
            raise ValueError('Missing on-shell variation')
        path.write_text(text.replace(call, '      call os_ew_shift(p(:,(/1,2,4,3/)),qes2,os_tree,os_ct)'))


def run(args, task=None):
    legs, cut, order = TASKS[args.index] if task is None else task
    a,b,c,d = legs
    folder = Path('ref'+str(args.index))
    ufo = args.ufo.resolve(strict=True)
    mg = native.mg
    root = native.prepare(args.mg.resolve(strict=True), args.work.resolve())
    dest = root/'models/loop_qcd_qed_sm'
    mg.check(not dest.is_symlink(), 'Use a private EW model')
    shutil.copytree(ufo,dest,dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns('__pycache__','*.pyc','*.pkl'))
    model = ew.prepare_ew(root)
    import quark_r2
    if quark_r2.required(legs, order):
        quark_r2.extend(root)
    ew_isr.fixed_beams(root)
    native.export(folder,command(legs,order),model)
    mg.integration_settings(folder,args.seed,args.points)
    if cut=='inclusive':
        import inclusive_ct
        ew.configure_ew(folder,c,a,order,shift=lambda q,beam:inclusive_ct.routine(beam,q,order))
    else:
        ew.configure_ew(folder,c,a+b,order)
    align_counterterm(folder, legs)
    keep_born = order=='QED' if cut=='inclusive' else (order=='QCD' or c.lower() not in QUARKS)
    select_ew(folder, include_born=keep_born)
    card_settings(folder,args.grid)
    source = measurement(legs,cut,order)
    (folder/'Cards/tagged.f').write_text(source)
    emitters = sum(p.lower() in QUARKS or p.lower() in LEPTON for p in legs)
    if order=='QCD':
        emitters = sum(p.lower() in QUARKS for p in legs)
    prepare_phase_space(folder,args.exponent,emitters, order=='QED' and a in LEPTON)
    if order=='QED' and (a in LEPTON or a in ('W+','W-')):
        ew_isr.patch(folder,args.exponent)
    mg.check(mg.integrate(folder),'Native integration failed')
    check_measurement(folder,source)
    print(next((folder/'Events').glob('run_*/res_1.txt')).read_text(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--list',action='store_true')
    p.add_argument('--index',type=int,choices=range(len(TASKS)))
    p.add_argument('--mg',type=Path)
    p.add_argument('--ufo',type=Path)
    p.add_argument('--work',type=Path)
    p.add_argument('--points',type=int,default=32768)
    p.add_argument('--grid',type=int,default=2048)
    p.add_argument('--seed',type=int)
    p.add_argument('--exponent',type=int,choices=(12,13,14),default=13)
    args=p.parse_args()
    if args.list:
        for i,(legs,cut,order) in enumerate(TASKS):
            print(i,' '.join(legs),cut,order,command(legs,order),sep='\t')
    else:
        if args.index is None or not args.work or not args.ufo or not args.mg:
            p.error('Supply --index, --work, --mg, --ufo')
        if args.seed is None:
            args.seed=310151+args.index
        if min(args.grid,args.points,args.seed)<=0:
            p.error('Provide positive settings')
        run(args)
