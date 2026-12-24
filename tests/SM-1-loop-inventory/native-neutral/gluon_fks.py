"""Independent fixed-order MadFKS calculation for a massive pair and incident gluons."""
import argparse
from pathlib import Path
import shutil

import massive as fks
import gluon_beams
import gluon_ct


def reactions():
    for beam in ('GA','GZ','Gh','GG'):
        for q in fks.QUARKS:
            yield (*beam, q, q.upper())
    for q in 'uct':
        down = fks.PARTNERS[q]
        yield ('W+', 'G', q, down.upper())
        yield ('W-', 'G', q.upper(), down)


TASKS = [(legs,'veto',order) for legs in reactions() for order in ('QCD','QED')]


def has_massive_partner(legs):
    return any(x not in ('G','A') for x in legs[:2])


def command(legs, order):
    a,b,c,d = map(fks.mg_name,legs)
    ng = legs[:2].count('G')
    return f'{a} {b} > {c} {d} QED={2-ng} QCD={ng} [{order}]'


def configure(folder, legs, order):
    a,b,q,_ = legs
    ew = fks.ew
    ew._massive.configure_ew(folder,q,a+b,
                             shift=lambda field,beam: gluon_ct.routine(field,beam,order))
    ew.configure_strong(folder)
    # Born has one factor of g_s per external gluon on each side
    # of the interference. A strong correction adds two powers.
    n = 2*legs[:2].count('G')
    k = n + (2 if order=='QCD' else 0)
    path = folder/'SubProcesses/BinothLHA.f'
    key = '      call os_ew_shift(p,qes2,os_tree,os_ct)'
    text = path.read_text()
    if text.count(key)!=1 or float(gluon_ct.op.GS)!=1.117:
        raise ValueError('Unexpected strong coupling convention')
    path.write_text(text.replace(key,key+f"""
      os_tree=os_tree*(g/1.117d0)**{n}
      os_ct=os_ct*(g/1.117d0)**{k}"""))
    fks.align_counterterm(folder,legs)
    fks.select_ew(folder,include_born=order=='QCD')


def run(args):
    legs,cut,order = TASKS[args.index]
    folder = Path('ref'+str(args.index))
    ufo = args.ufo.resolve(strict=True)
    native = fks.native
    mg = native.mg
    root = native.prepare(args.mg.resolve(strict=True),args.work.resolve())
    dest = root/'models/loop_qcd_qed_sm'
    mg.check(not dest.is_symlink(),'Use a private EW model')
    shutil.copytree(ufo,dest,dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns('__pycache__','*.pyc','*.pkl'))
    model = fks.ew.prepare_ew(root)
    import quark_r2
    if quark_r2.required(legs, order):
        quark_r2.extend(root)
    fks.ew_isr.fixed_beams(root)
    native.export(folder,command(legs,order),model)
    mg.integration_settings(folder,args.seed,args.points)
    configure(folder,legs,order)
    fks.card_settings(folder,args.grid)
    source = fks.measurement(legs,cut)
    (folder/'Cards/tagged.f').write_text(source)
    fks.prepare_phase_space(folder,args.exponent)
    if order=='QCD':
        gluon_beams.patch(folder, massive_partner=has_massive_partner(legs))
    elif legs[0] in ('W+','W-'):
        fks.ew_isr.patch(folder,args.exponent)
    mg.check(mg.integrate(folder),'Native integration failed')
    fks.check_measurement(folder,source)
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
            args.seed=530211+args.index
        if min(args.grid,args.points,args.seed)<=0:
            p.error('Provide positive settings')
        run(args)
