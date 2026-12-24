#!/usr/bin/env python3
"""MadFKS gluon-only dijet coefficient at fixed incident energies."""
import argparse
from pathlib import Path
import shutil

from integrate import card_settings, check_measurement, prepare_phase_space, select_ew, native
import ew
import ew_isr
import gluon_beams

HERE=Path(__file__).resolve().parent


def generate(args):
    ufo=args.ufo.resolve(strict=True)
    root=native.prepare(args.mg.resolve(strict=True),args.work.resolve())
    dest=root/'models/loop_qcd_qed_sm'
    native.mg.check(not dest.is_symlink(),'Use a private model')
    shutil.copytree(ufo,dest,dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns('__pycache__','*.pyc','*.pkl'))
    model=ew.prepare_ew(root)
    ew_isr.fixed_beams(root)
    folder=Path('refGG')
    native.export(folder,'g g > g g QCD=2 QED=0 [QCD]',model)
    return folder


def measure(asymmetric):
    leading,second,radius = ('100d0','60d0','0.6d0') if asymmetric else ('150d0','150d0','0.4d0')
    return ((HERE/'elastic-jets.f').read_text().replace('@SECOND@',second)
                .replace('@LEAD@',leading).replace('@RADIUS@',radius))


def configure(folder,args):
    import elastic_ct
    native.mg.integration_settings(folder,args.seed,args.points)
    elastic_ct.configure(folder)
    select_ew(folder,include_born=True)
    card_settings(folder,args.grid)
    source=measure(args.asymmetric)
    (folder/'Cards/tagged.f').write_text(source)
    prepare_phase_space(folder,13,emitters=0)
    gluon_beams.patch(folder)


def integrate(folder,args):
    native.mg.check(native.mg.integrate(folder),'Native integration failed')
    check_measurement(folder,measure(args.asymmetric))
    print(next((folder/'Events').glob('run_*/res_1.txt')).read_text(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mg',type=Path,required=True)
    p.add_argument('--ufo',type=Path,required=True)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--points',type=int,default=32768)
    p.add_argument('--grid',type=int,default=2048)
    p.add_argument('--seed',type=int,default=535151)
    p.add_argument('--asymmetric',action='store_true')
    args=p.parse_args()
    if min(args.grid,args.points,args.seed)<=0:
        p.error('Provide positive settings')
    folder=generate(args)
    configure(folder,args)
    integrate(folder,args)
