#!/usr/bin/env python3
"""Run a particle-list export, check the soft limit and integrate in both hosts."""
import argparse
import csv
import ctypes
import json
import math
import shutil
import tempfile
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'csource/sm_loop_hosts'))
from sm_measurement import radiation_probes


def families():
    kinds = set("bosonpair chargedboson gluonquark quarkpair quarkcurrent semileptonic "
                "elastic leptonic fourgluon".split())
    result = []
    with (Path(__file__).parent/'four-point.tsv').open() as source:
        for row in csv.DictReader(source, delimiter='\t'):
            key = row['sample_selector'].split('.')[0]
            if key in kinds or (key == 'exchangepair' and any(len(x) == 1 for x in row['family'].split())):
                result.append((key,row['family']))
    if len(result) != 197 or len(set(result)) != len(result):
        raise ValueError('Unexpected four-point radiation inventory')
    return result


def benchmark_settings(index, kind, legs):
    """Reproduce the survey statistics without reading any previously calculated rates."""
    if kind=='fourgluon':
        return dict(points=12, iterations=3, seed=8411, jet_draws=1048576,
                    reference_points=64, reference_seed=27364)
    # More host samples for charged-current scattering and associated
    # photon or gluon beams. These choices affect sampling only.
    currents = kind in ('leptonic','semileptonic','exchangepair')
    fields = set(legs.split())
    charged_beam = kind in ('bosonpair','gluonquark') and bool(fields & {'W+','W-'})
    mixed = charged_beam and bool(fields & {'A','G'})
    wz_leptons = charged_beam and 'Z' in fields and bool(fields & {'ne','Ne','nm','Nm','nl','Nl'})
    settings = dict(points=12 if kind=='gluonquark' else 24, iterations=3,
                    seed=8411 if kind=='gluonquark' else 13471, radiation_samples=32,
                    reference_points=16, reference_samples=1024,
                    reference_seed=8827+index, reference_real_seed=87631+index)
    if currents:
        settings.update(points=160, iterations=4, seed=24453+index, map_cut=True)
    elif kind=='elastic':
        settings.update(points=64, seed=26127+index, map_cut=True)
    elif wz_leptons:
        settings.update(seed=24453+index, map_cut=True)
    elif mixed or index in (65,182):
        settings.update(points=64, seed=20241+index)
    # Follow-up independent grids for the least precise controls
    # and both charges of W + photon to either light quark pair.
    if kind=='semileptonic' or wz_leptons or index in (11,15,19,37,43,53,65,69,182,186):
        settings.update(reference_points=64, reference_seed=11537+index,
                        reference_real_seed=145637+index)
    if wz_leptons or index==186:
        # Resolve the forward peak with more angles and 512 real samples each.
        settings.update(reference_samples=512)
    # Use 64 strata for all four-lepton exchanges. The differential
    # weights can vary steeply in the last interval.
    if kind in ('exchangepair','leptonic','elastic'):
        settings.update(reference_points=128, reference_samples=512,
                        reference_seed=17639+index, reference_real_seed=165367+index)
    return settings


def check_angular_map(library,info):
    """Test the change of variables without assuming a particular matrix element."""
    q,cut = info['energy_GeV'],info['abs_cos_max']
    def pair(i,z):
        m,n = info['masses'][i:i+2]
        e = (q*q+(m-n)*(m+n))/(2*q)
        k = math.sqrt((e-m)*(e+m))
        x = k*math.sqrt(1-z*z)
        return [e,x,0.,k*z,q-e,-x,0.,-k*z]
    def at(z):
        return (ctypes.c_double*16)(*pair(0,1.),*pair(2,z))
    direct,mapped = library.hc_event_part,library.hc_mapped_part
    for callback in (direct,mapped):
        callback.argtypes = [ctypes.POINTER(ctypes.c_double),ctypes.c_int]
        callback.restype = ctypes.c_double
    # z=0 is fixed by the map. The same radiation samples must appear
    # on both sides, including for the two separately integrated signs.
    for part in (0,1,2):
        if not math.isclose(mapped(at(0.),part),cut*direct(at(0.),part),rel_tol=2e-12):
            raise ValueError('Wrong angular Jacobian')
    edge = at((1+cut)/2)
    if direct(edge,1)!=0 or not mapped(edge,1)>0:
        raise ValueError('Direct and remapped cuts are inconsistent')


def probe(path):
    info = json.loads((path/'inputs.json').read_text())
    library = ctypes.CDLL((path/'provider/build/location').read_text())
    if info.get('map_cut'):
        check_angular_map(library,info)
    if info['provider'] == 'four_gluon':
        if not (path/'radiation.json').exists():
            raise ValueError('Missing resolved jet integration')
        return
    coeff = library.hc_coefficients
    coeff.argtypes = [ctypes.c_double,ctypes.POINTER(ctypes.c_double)]
    radiate = library.hc_radiation_check
    radiate.argtypes = [ctypes.c_double]*4 + [ctypes.c_int,ctypes.POINTER(ctypes.c_double)]
    with (path/'points.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t',lineterminator='\n')
        w.writerow('z born virtual pole soft integrated_pole remainder sum boson fraction real soft_limit jacobian'.split())
        angles, fractions = radiation_probes(info)
        for z in angles:
            x = (7*ctypes.c_double)()
            if coeff(z,x) or not all(map(math.isfinite,x)):
                raise ValueError('Failed virtual or radiation integral')
            if abs(x[2]+x[4])>1.e-7*x[0]:
                raise ValueError('Failed IR cancellation')
            for g in range(1 + int(info['real_gluon'])):
                for frac in fractions:
                    r = (3*ctypes.c_double)()
                    if radiate(z,frac,.32,1.78,g,r) or not all(map(math.isfinite,r)):
                        raise ValueError('Nonfinite real emission')
                    w.writerow([z,*x,'G' if g else 'A',frac,*r])
                    f.flush()
                    if frac==fractions[-1] and not math.isclose(r[0],r[1],rel_tol=2.e-4):
                        raise ValueError(f'Soft check failed for {g=} at {z=}: {r[0]} vs {r[1]}')


def reserve(root, index, run):
    """Make an interrupted survey visible even if the export itself fails."""
    root.mkdir(exist_ok=True, parents=True)
    inventory = root/'families.tsv'
    expected = ''.join(f'{i}\t{k}\t{legs}\n' for i,(k,legs) in enumerate(families()))
    if not inventory.exists():
        # Array tasks can start concurrently. Install a complete file.
        with tempfile.NamedTemporaryFile(mode='w',dir=root,delete=False) as tmp:
            tmp.write(expected)
        Path(tmp.name).replace(inventory)
    if inventory.read_text()!=expected:
        raise ValueError('The survey inventory has changed')
    for name in ('reports','references'):
        if any(job.name.isdigit() and int(job.name)>=run and (job/str(index)).exists()
               for job in (root/name).glob('*')):
            raise ValueError(f'Use a larger --run-id for index {index}')
    for name in ('reports','references'):
        (root/name/str(run)/str(index)).mkdir(parents=True,exist_ok=False)


def collect(path, root, index, run):
    """Preserve only reproducible small records, never a generated installation."""
    jets = json.loads((path/'inputs.json').read_text())['provider']=='four_gluon'
    host = ['inputs.json','rates.tsv','components.tsv','radiation.json' if jets else 'points.tsv']
    ref = ['inputs.json','rates.tsv','comparison.tsv']
    ref.extend(['events.csv','averaged.csv','diagnostics.json'] if jets else
               ['points.tsv','virtual.csv','integrand.csv','real.tsv','sampling.json'])
    for name, src, files in [('reports',path,host), ('references',path/'native',ref)]:
        target = root/name/str(run)/str(index)
        # Publish the manifest last. The auditor requires it on both sides.
        for file in files:
            if file!='inputs.json':
                shutil.copyfile(src/file, target/file)
        shutil.copyfile(src/'inputs.json', target/'inputs.tmp')
        (target/'inputs.tmp').replace(target/'inputs.json')


def main():
    p=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    p.add_argument('--records',type=Path,help='Archive compact reports from both hosts and --native-ufo')
    p.add_argument('--run-id',type=int,default=1,help='Unique increasing run number for --records')
    p.add_argument('--index',type=int,choices=range(197),metavar='0..196')
    sampling=p.add_mutually_exclusive_group()
    sampling.add_argument('--benchmark',action='store_true',
                          help='Reproduce the archived sampling settings, including each angular map')
    sampling.add_argument('--map-cut',action=argparse.BooleanOptionalAction,default=None,
                          help='Sample the accepted angular interval directly (default for new runs)')
    p.add_argument('--build',type=Path)
    p.add_argument('--output',type=Path)
    p.add_argument('--probe',type=Path)
    p.add_argument('--list',action='store_true')
    args, extra=p.parse_known_args()
    if args.list:
        for i,row in enumerate(families()):
            print(i,*row,sep='\t')
        return
    if args.probe:
        probe(args.probe)
        return
    if args.build is None or args.output is None or args.index is None:
        p.error('Supply --index, --output and --build or select --list')
    if args.records and (args.run_id<1 or not any(x.split('=')[0]=='--native-ufo' for x in extra)):
        p.error('--records requires --native-ufo and a positive --run-id')
    key,legs=families()[args.index]
    if args.benchmark:
        flags = {x.split('=')[0] for x in extra}
        if '--native-ufo' not in flags or not {'--calchep','--madgraph'}.issubset(flags):
            p.error('--benchmark requires --calchep, --madgraph and --native-ufo')
        allowed = {'--spinas','--madgraph','--calchep','--native-ufo'}
        other = sorted(f for f in flags if f.startswith('--') and f not in allowed)
        if other:
            p.error('Omit --benchmark to override '+', '.join(other))
        settings = benchmark_settings(args.index,key,legs)
        # Runs archived before the change of default rejected angles
        # outside the cut unless the map was requested explicitly.
        args.map_cut = settings.pop('map_cut',False)
        for name,value in settings.items():
            option = '--'+name.replace('_','-')
            extra.extend([option] if value is True else [option,str(value)])
    extra.append('--no-map-cut' if args.map_cut is False else '--map-cut')
    print(key,legs,flush=True)
    directory=args.output.resolve()
    build=args.build.resolve()
    if args.records:
        reserve(args.records,args.index,args.run_id)
    subprocess.run([build/'hepcat-loop',ROOT/'models',*legs.split(),'--spinas',directory],check=True)
    subprocess.run([sys.executable,directory/'run_hosts.py','--build',build,*extra],check=True)
    probe(directory/'integration')
    if args.records:
        collect(directory/'integration', args.records, args.index, args.run_id)


if __name__=='__main__':
    main()
