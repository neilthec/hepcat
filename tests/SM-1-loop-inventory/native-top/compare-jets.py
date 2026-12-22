#!/usr/bin/env python3
"""Run the same tagged-jet measurement through SPINAS and through MadFKS.

The MG directory is copied into scratch by run.py. No exported HEPCAT
matrix elements, counterterms, grids or sampling data are given to MadFKS.
Use --collect to audit distributed host jobs without starting an integration.
"""
import argparse
import json
import math
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
checks = runpy.run_path(str(HERE.parent/'radiation-report.py'))
read = checks['read_table']
require = checks['require']
number = checks['number']
FLAVOURS = 'bctsud'
HOSTS = checks['HOSTS']
FIELD = runpy.run_path(str(HERE/'run.py'))['FIELD']


def survey(args, q, alt):
    base = args.output/('20GeV' if alt else '10GeV')
    project = base/'projects'/q
    project.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([args.build/'hepcat-loop',ROOT/'models','A','A',q,q.upper(),
                    '--spinas',project],check=True)
    i = FLAVOURS.index(q)
    subprocess.run([sys.executable,'-B',project/'run_hosts.py','--build',args.build,
                    '--models',ROOT/'models','--spinas',args.spinas,'--madgraph',args.madgraph,
                    '--calchep',args.calchep,'--tagged-jets','--qcd-only','--map-cut',
                    '--jet-radius','.4','--tag-pt','40','--cut','.8','--roots','500',
                    '--points','85' if alt else '40','--iterations','3',
                    '--radiation-samples','96','--radiation-fraction','.08' if alt else '.04',
                    '--jet-draws','393216' if alt else '262144',
                    '--jet-seed',str((65526 if alt else 75841)+i),
                    '--seed',str((11941 if alt else 15841)+i),'--output',base/q],check=True)


def reference(directory, q, ref):
    """Reject mismatched fields and replays without the original diagnostics."""
    require(ref['flavour']==q and ref['ufo_field']==FIELD[q], 'Wrong massive field for '+q)
    if ref['variant']=='stock':
        require(int(ref['stock_pole_pass'])==20, 'Stock pole checks failed')
        return
    require(ref['variant']=='resolved', 'Unexpected reference variant')
    failures = [r for r in read(directory/'stock-failures.tsv') if r['flavour']==q]
    controls = [r for r in read(directory/'controls.tsv') if r['flavour']==q]
    require(len(failures)==1 and int(failures[0]['passed'])==int(ref['stock_pole_pass'])==0
            and int(failures[0]['failed'])==20, 'Missing original stock failure')
    require(sorted(r['variant'] for r in controls)==['scan','stable'], 'Missing resolution control')
    for r in failures+controls:
        require(r['ufo_field']==FIELD[q] and number(r,'mass_GeV')==number(ref,'mass_GeV'),
                'Wrong field or mass in replay evidence')
    for r in controls:
        require(all(number(r,k)==number(ref,k) for k in ('alpha_s','aEWM1','mu_GeV')) and
                int(r['pole_pass'])==20 and int(r['soft_pass'])==2 and
                int(r['exceptional'])==0 and number(r,'error_pb')>0, 'Invalid resolution control')
        if r['variant']=='scan':
            sigma=math.hypot(number(r,'error_pb'),number(ref,'error_pb'))
            require(r['seed']!=ref['seed'] and
                    abs(number(r,'signed_pb')-number(ref,'signed_pb'))<=4*sigma,
                    'Check angular resolution and independent seed')


def audit(path, ref, q, energy):
    data = json.loads((path/'inputs.json').read_text())
    checks['benchmark_inputs'](data)
    require(data['provider']=='boson_pair' and data['legs']==['A','A',q,q.upper()] and
            data['channel']=='AA' and data['radiation']=='massive subtraction' and
            data['energy_GeV']==500 and data['abs_cos_max']==.8 and data['widths']==0 and
            data['pdf'] is False and data['qcd_only'] is True and data['tagged_jets'] is True
            and data['jet_radius']==.4 and data['tag_pt_GeV']==40 and
            not any(data.get(k) for k in ('resolved_jets','dressed_veto','transfer_guard',
                                          'minimum_recoil_GeV','central_tags')) and
            data['maximum_radiated_fraction']==energy/250 and data['real_gluon'] is True,
            'Unmatched HEPCAT jet definition')
    m = data['model']
    require(ref['flavour']==q and number(ref,'mass_GeV')==data['masses'][2] and
            math.isclose(number(ref,'mu_GeV'),m['scale'],rel_tol=1e-12) and
            math.isclose(number(ref,'alpha_s'),m['alpha_s'],rel_tol=1e-8) and
            math.isclose(number(ref,'aEWM1'),1/m['alpha'],rel_tol=3e-8),
            'Unmatched MadFKS parameters')
    require(int(ref['pole_pass'])==20 and int(ref['soft_pass'])==2 and
            int(ref['madloop_calls'])>0 and int(ref['exceptional'])==0 and
            (ref['variant'],int(ref['stock_pole_pass'])) in [('stock',20),('resolved',0)],
            'Missing or failed MadFKS stability checks')
    result = dict(flavour=q,process='A A -> '+q+' '+q.upper(), group='bosonpair',
                  separator_GeV=energy, reference=ref['variant'],
                  mg_pb=number(ref,'signed_pb'),mg_error_pb=number(ref,'error_pb'))
    require(result['mg_error_pb']>0,'Invalid reference error')
    checks['host_rates'](path,result)
    checks['signed_components'](path,data,result)
    checks['pulls'](result)
    shared = number(json.loads((path/'radiation.json').read_text()),'shared_sampling_error_pb')
    require(shared>0 and all(result[h+'_error_pb']>=shared for h in HOSTS),
            'Missing common real-emission error')
    result['shared_error_pb']=shared
    for k in ('seed','points','iterations','radiation_samples','jet_draws','jet_seed'):
        result[k]=data[k]
    return result


def collect(root, flavours):
    records = read(root/'madfks/native.tsv')
    refs = {r['flavour']:r for r in records}
    require(len(records)==len(refs) and set(flavours)<=refs.keys(),'Missing or duplicate reference')
    rows = []
    for q in flavours:
        reference(root/'madfks',q,refs[q])
        a,b = [audit(root/f'{e}GeV'/q,refs[q],q,e) for e in (10,20)]
        require(a['seed']!=b['seed'] and a['jet_seed']!=b['jet_seed'],'Repeated seeds')
        for h in HOSTS:
            sigma = math.hypot(a[h+'_error_pb'],b[h+'_error_pb'])
            shift = (b[h+'_pb']-a[h+'_pb'])/sigma
            a[h+'_separator_pull']=b[h+'_separator_pull']=shift
        rows.extend([a,b])
    checks['write_table'](root/'comparison.tsv', list(rows[0]), rows)
    for row in rows:
        print(row['process'], row['separator_GeV'], 'GeV', row['reference'],
              *(f"{h} {row[h+'_pb']:.6g} +/- {row[h+'_error_pb']:.3g} pb" for h in HOSTS),
              f"max pull {row['max_abs_pull']:.2f}")
    require(all(max(r['max_abs_pull'],*(abs(r[h+'_separator_pull']) for h in HOSTS))<=4
                for r in rows), 'Inspect comparison.tsv for a discrepancy or poor convergence')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--collect',action='store_true')
    p.add_argument('--build',type=Path)
    p.add_argument('--spinas',type=Path,default=ROOT.parent/'spinas')
    p.add_argument('--madgraph',type=Path,default=ROOT.parent/'MadGraph')
    p.add_argument('--calchep',type=Path,default=ROOT.parent/'CalcHEP/calchep_3.9.2')
    p.add_argument('--channels',nargs='+',choices=list(FLAVOURS),default=list('bct'))
    p.add_argument('--replay',action='store_true',help='Run separate light-mass precision controls')
    args=p.parse_args()
    args.output=args.output.resolve()
    flavours=list(dict.fromkeys(args.channels))
    if not args.collect:
        if not args.build:
            p.error('Specify the one-loop --build or --collect')
        args.output.mkdir(parents=True,exist_ok=False)
        subprocess.run([sys.executable,'-B',HERE/'run.py',args.madgraph,
                        '--work',args.output/'madfks','--channels',*flavours,
                        *(['--replay'] if args.replay else [])],check=True)
        for q in flavours:
            for alt in (False,True):
                survey(args,q,alt)
    collect(args.output,flavours)


if __name__=='__main__':
    main()
