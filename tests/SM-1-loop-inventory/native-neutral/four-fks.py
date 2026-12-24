#!/usr/bin/env python3
"""Independent, all-order MadFKS comparison for radiation from four quarks."""
import argparse
from pathlib import Path
import shutil

import massive as fks
from four_quarks import channels, routine, terms

TASKS = list(channels())


def process(group, a, b):
    x,y,u,v = terms.state(a,b,group)
    return (f'{x} {y}~ > {u} {v}~ QED=2 QCD='+
            ('0' if group=='charged' else '2')+' [QED QCD]')


def counterterms(folder, group, a, b):
    count = 2 if group=='charged' else 4
    insert_shift(folder, count, routine(group,a,b))


def insert_shift(folder, count, variation):
    fks.ew._massive.setup_madloop(folder, count)
    fks.ew.configure_strong(folder)
    path = folder/'SubProcesses/BinothLHA.f'
    text = path.read_text()
    decl = '      double precision p(0:3,nexternal-1)\n'
    marker = '      if(cs_run) then'
    if text.count(decl)!=1 or text.count(marker)!=1:
        raise ValueError('Unrecognized BinothLHA.f')
    text = text.replace(decl,decl+"""      double precision os_tree,os_ct(2,0:3)
      integer os_power
""")
    text = text.replace(marker, f"""      if(nsqso.ne.{count}.or.(mc_hel.ne.0.and..not.firsttime))
     & error stop 'Four-quark spin sum'
      call four_shift(p,qes2,g,os_tree,os_ct)
      if(abs(os_tree-born_wgt).gt.1d-6*os_tree)then
        print *, 'OS Born mismatch',os_tree,born_wgt,p
        error stop 'Four-quark tree mismatch'
      endif
      do i=1,nsqso
        if(.not.keep_order(i))error stop 'Missing correction order'
        do j=1,nsplitorders
          amp_orders(j)=getordpowfromindex_ML5(j,i)
        enddo
        os_power=amp_orders(qcd_pos)/2
        if(2*os_power.ne.amp_orders(qcd_pos).or.
     &     amp_orders(qed_pos)+2*os_power.ne.6)
     &     error stop 'Mixed coupling order'
        iamp=orders_to_amp_split_pos(amp_orders)
        virt_wgt=virt_wgt+os_ct(1,os_power)
        single=single+os_ct(2,os_power)
        amp_split_finite_ML(iamp)=amp_split_finite_ML(iamp)
     &                                +os_ct(1,os_power)
        amp_split_poles_ML(iamp,1)=amp_split_poles_ML(iamp,1)
     &                                +os_ct(2,os_power)
      enddo
"""+marker)
    path.write_text(text+'\n'+variation)


def run(args, task=None):
    group,a,b = TASKS[args.index] if task is None else task
    integrate(args, process(group,a,b), lambda folder: counterterms(folder,group,a,b))


def integrate(args, command, install):
    mg = fks.native.mg
    ufo = args.ufo.resolve(strict=True)
    root = fks.native.prepare(args.mg.resolve(strict=True),args.work.resolve())
    dest = root/'models/loop_qcd_qed_sm'
    mg.check(not dest.is_symlink(), 'Use a private model')
    shutil.copytree(ufo,dest,dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__','*.pkl','*.pyc'))
    model = fks.ew.prepare_ew(root)
    fks.ew_isr.fixed_beams(root)
    folder = Path('ref'+str(args.index))
    fks.native.export(folder,command,model)
    install(folder)
    mg.integration_settings(folder,args.seed,args.points)
    fks.select_ew(folder,include_born=True)
    fks.card_settings(folder,args.grid)
    cut = (fks.HERE/'veto.f').read_text()
    (folder/'Cards/tagged.f').write_text(cut)
    fks.prepare_phase_space(folder,args.exponent,emitters=4,incoming=True)
    fks.native.stable_radiation(folder,emitters=4,incoming=True,matrix=2)
    fks.ew_isr.patch(folder,args.exponent)
    mg.check(mg.integrate(folder),'Native integration failed')
    fks.check_measurement(folder,cut)
    run, = (folder/'Events').glob('run_*/res_1.txt')
    print(run.read_text())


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
        for i,case in enumerate(TASKS):
            print(i,*case,process(*case),sep='\t')
    else:
        if args.index is None or not args.work or not args.ufo or not args.mg:
            p.error('Supply --index, --work, --mg and --ufo')
        if args.seed is None:
            args.seed = 324419+args.index
        if min(args.points,args.grid,args.seed) <= 0:
            p.error('Require positive sampling parameters')
        run(args)
