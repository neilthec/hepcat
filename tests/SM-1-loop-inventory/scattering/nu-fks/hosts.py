#!/usr/bin/env python3
"""Run the public export and both integration hosts for a physical crossing."""
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys

from transfer_channels import channels

ROOT = Path(__file__).resolve().parents[4]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group()
    group.add_argument('--lepton-pair',action='store_true',help='Quark annihilation to leptons')
    group.add_argument('--final-gluon',action='store_true',help='Exclusive jets with final gluons')
    group.add_argument('--gluon',action='store_true',help='Gluon beam scattering on a quark')
    group.add_argument('--compton-w',action='store_true',help='Physical charged-vector scattering on a fermion')
    group.add_argument('--compton',action='store_true',help='Neutral boson scattering on charged matter')
    group.add_argument('--weak',action='store_true',help='Charge transfer between distinct doublets')
    group.add_argument('--paired',action='store_true',help='Use two quarks of the same doublet')
    group.add_argument('--quarks',action='store_true',help='Use distinct quark beams from different doublets')
    group.add_argument('--identical',action='store_true',help='Use identical charged lepton beams')
    group.add_argument('--charged',action='store_true',help='Use two distinct massive fermions')
    group.add_argument('--partners',action='store_true',help='Use the 12 reactions with charged exchange')
    reactions=list(channels())
    p.add_argument('--index',required=True,type=int)
    p.add_argument('--export-only',action='store_true',
                   help='Inspect the public project without integrating or recording a rate')
    for key in ('project','build','records','madgraph','calchep','spinas'):
        p.add_argument('--'+key,type=Path,required=key in ('project','build'))
    p.add_argument('--points',type=int,default=128)
    p.add_argument('--iterations',type=int,default=4)
    p.add_argument('--radiation-samples',type=int,default=32)
    p.add_argument('--seed',type=int)
    p.add_argument('--survey-workers',type=int,choices=(1,2,3,4),default=1)
    p.add_argument('--resume-from',type=Path,help='Earlier public integration output for this crossing')
    a=p.parse_args()
    if a.export_only and (a.resume_from or a.survey_workers!=1):
        p.error('Survey options require an integration')
    if not a.export_only and not all((a.records,a.madgraph,a.calchep,a.spinas)):
        p.error('Integration requires --records, --madgraph, --calchep and --spinas')
    if a.quarks or a.paired:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'quark-fks'))
        if a.paired:
            from paired_channels import channels as quarks
        else:
            from quark_channels import channels as quarks
        reactions=list(quarks())
        if a.index>=len(reactions):
            p.error('Quark transfer index out of range')
    if a.identical:
        reactions=[(a,)*4 for a in 'eEmMlL']
        if a.index>=len(reactions):
            p.error('Identical lepton index out of range')
    if a.charged:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'charged-fks'))
        from charged_channels import channels as massive
        reactions=list(massive())
        if a.index>=len(reactions):
            p.error('Charged index out of range')
    if a.partners:
        from partner_channels import channels as partners
        reactions=list(partners())
        if a.index>=len(reactions):
            p.error('Partner index out of range')
    if a.weak:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'weak-fks'))
        from weak_channels import channels as weak
        reactions=list(weak())
    if a.lepton_pair:
        import runpy
        folder=Path(__file__).resolve().parents[1]/'quark-leptons'
        reactions=list(runpy.run_path(str(folder/'order.py'))['channels']())
    if a.final_gluon:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'gluon-jets'))
        from jet_channels import channels as jets
        reactions=list(jets())
    if a.compton or a.compton_w or a.gluon:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'compton-fks'))
        if a.gluon:
            from g_channels import channels as compton
        elif a.compton_w:
            from w_channels import channels as compton
        else:
            from compton_channels import channels as compton
        reactions=list(compton())
    if not 0<=a.index<len(reactions):
        p.error('Transfer index out of range')
    n,f,u,v=reactions[a.index]
    def reverse(x):
        if x in ('A','Z','h','G'):
            return x
        if x in ('W+','W-'):
            return 'W+' if x=='W-' else 'W-'
        return x[0].swapcase()+x[1:]
    incoming=[n,f,reverse(u),reverse(v)]
    models=ROOT/'models'
    inverse=a.final_gluon and n.lower() in tuple('udcstb')
    crossing=['--physical-order',n,f,u,v] if inverse else []
    strict=[] if inverse else ['--require-crossing']
    subprocess.run([a.build/'hepcat-loop',models,*incoming,*strict,
                    '--list','--spinas',a.project],check=True)
    data=json.loads((a.project/'integration.json').read_text())
    with (a.project/'process.tsv').open() as stream:
        rows=list(csv.DictReader(stream,delimiter='\t'))
    expected={'ew','qcd'} if data['real_gluon'] else {'ew'}
    provider='quark_pair' if a.quarks or a.paired else 'neutral_transfer'
    if a.quarks or a.paired:
        expected={'qcd.8','qcd.1','mixed.1','mixed.8','ew.1'}
        if a.paired:
            expected.add('ew.8')
    if a.weak:
        provider='weak_transfer'
        expected={'ew.1'}
        if data['real_gluon']:
            expected.add('mixed.1')
        if n.lower() in 'udscbt':
            expected.add('mixed.8')
    if a.compton or a.compton_w:
        provider='boson_transfer'
        expected={'ew','qcd'} if f.lower() in tuple('udscbt') else {'ew'}
    if a.lepton_pair:
        provider='quark_leptons'
        expected={'ew','qcd'}
    if a.gluon or a.final_gluon:
        provider='gluon_quark'
        expected={'ew','qcd'}
    if inverse:
        source=data['legs']
        if (sorted(map(reverse,source[:2]))!=sorted([u,v]) or
                sorted(map(reverse,source[2:]))!=sorted([n,f])):
            raise ValueError('Unexpected conjugate project')
        incoming=[*source[:2],*map(reverse,source[2:])]
    kinds={r['selector'].split('.')[-1] if inverse else r['selector'].split('.',4)[-1] for r in rows}
    if (data['provider']!=provider or (not inverse and data['legs']!=list(reactions[a.index]))
            or kinds!=expected or any(r['canonical_all_incoming'].split()!=incoming for r in rows)):
        raise ValueError('Wrong transfer, charge assignment or corrections')
    if a.export_only:
        if not (a.project/'run_hosts.py').is_file():
            raise ValueError('Missing public host launcher')
        if inverse:
            sys.path.insert(0,str(ROOT/'csource/sm_loop_hosts'))
            from boson_inverse import reorder
            if reorder(data,[n,f,u,v])['legs'] != [n,f,u,v]:
                raise ValueError('Wrong physical order for annihilation')
        print('EXPORT_ONLY',a.index,n,f,'->',u,v)
        return
    seed=a.seed if a.seed is not None else 19131+a.index
    options = ['--survey-workers',str(a.survey_workers)] if a.survey_workers!=1 else []
    if a.resume_from:
        options.extend(['--resume-from',a.resume_from])
    subprocess.run([sys.executable,'-B',a.project/'run_hosts.py',*crossing,*options,
                    '--build',a.build,'--models',models,'--spinas',a.spinas,
                    '--calchep',a.calchep,'--madgraph',a.madgraph,
                    '--points',str(a.points),'--iterations',str(a.iterations),
                    '--seed',str(seed),'--radiation-samples',str(a.radiation_samples)],check=True)
    measured=json.loads((a.project/'integration/inputs.json').read_text())
    if measured['legs']!=[n,f,u,v] or (a.final_gluon and not measured.get('final_gluon')):
        raise ValueError('Host integrated the wrong physical process')
    dest=a.records/str(a.index)
    dest.mkdir(parents=True,exist_ok=False)
    for name in ('inputs.json','rates.tsv','components.tsv'):
        shutil.copy2(a.project/'integration'/name,dest/name)
    if a.resume_from:
        shutil.copy2(a.project/'integration/resume.json',dest)
    shutil.copy2(a.project/'process.tsv',dest)


if __name__=='__main__':
    main()
