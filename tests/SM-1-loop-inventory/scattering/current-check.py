#!/usr/bin/env python3
"""Test the native on-shell local variations against independent MadLoop spin projections."""
import argparse
import csv
import json
from math import sqrt, isfinite
from pathlib import Path
import subprocess
import tempfile

from current_ct import TASKS, HERE, final_neutrinos, routine, terms


def check(folder, task, first, tables=None):
    kind, legs, order = task
    source, program = folder/'check.f', folder/'check'
    source.write_text("""      program check
      implicit none
      double precision p(0:3,4),v(2),b,mu2
      integer ierr
      do
        read(*,*,iostat=ierr) mu2, p
        if (ierr.lt.0) exit
        if (ierr.ne.0) error stop 'invalid point'
        call os_ew_shift(p,mu2,b,v)
        write(*,*) b,v
      enddo
      end
"""+routine(*task,first))
    subprocess.run(['gfortran','-O1','-o',program,source],check=True)
    a,b,c,d = legs
    inverse_nu = task in final_neutrinos()
    initial_quarks = kind=='semileptonic' and a.lower() in 'udcsbt'
    if kind=='semileptonic':
        beam,field = (a,d.swapcase()) if initial_quarks else (b.swapcase(),c)
        prefix = 'ew-' if order=='QED' else 'qcd-'
        labels = ('w','up','down')
    elif kind=='leptonic':
        beam,field = b.swapcase(),d.swapcase()
        prefix,labels = '',('w','scalar')
    elif kind=='elastic':
        beam,field,prefix,labels = a,c,'',('ct',)
    else:
        prefix = ('partners-' if c=='n'+a else 'direct-') if inverse_nu else 'charged-'
        beam,field,labels = a,c,('s','t','scalar')
    path = HERE.parents[1]/'checks'/(kind+('-current' if kind.endswith('leptonic') else '-pair')+'-madloop')
    if tables is not None:
        path = tables
    def rows(name):
        with (path/(prefix+name+'.csv')).open() as f:
            for row in csv.DictReader(f):
                if (row['beam'],row['field'])==(beam,field):
                    yield (tuple(float(row[k]) for k in ('energy','cosine','mu')),row)
    expected = {}
    for key,r in rows('averaged'):
        if key in expected:
            raise ValueError('Duplicate spin average')
        factor=1 if inverse_nu or initial_quarks or kind=='elastic' else 4 if kind=='exchange' else 2
        expected[key] = [float(r['born'])/factor,0.,0.]
    seen = set()
    for key,r in rows('subtractions'):
        spin = tuple(r['h'+str(i)] for i in range(1,5))
        if (key,spin) in seen:
            raise ValueError('Repeated spin')
        seen.add((key,spin))
        for i,part in enumerate(('re','pole'),1):
            expected[key][i] += sum(float(r[label+'_'+part]) for label in labels)/(36 if initial_quarks else 4)
    if len(expected)!=4 or len(seen)!=dict(semileptonic=32,leptonic=16,elastic=64,exchange=16)[kind]:
        raise ValueError(f'Incomplete reference for {task}, found {len(expected)} and {len(seen)}')
    m,n,u,v = [float(terms.external_data(f.lower(),'ew','physical')[0]) for f in legs]
    lines=[]
    for energy,x,mu in expected:
        ea = (energy**2+m**2-n**2)/(2*energy)
        ec = (energy**2+u**2-v**2)/(2*energy)
        k,p = sqrt(ea**2-m**2),sqrt(ec**2-u**2)
        transverse = p*sqrt(1-x*x)
        legs = [(ea,0,0,k), (energy-ea,0,0,-k),
                (ec,transverse,0,p*x), (energy-ec,-transverse,0,-p*x)]
        if first==4:
            # Reordered MadFKS daughters, with a boost transverse to the beam.
            legs[2],legs[3]=legs[3],legs[2]
            legs=[(1.25*e,x,0.75*e,z) for e,x,_,z in legs]
        vals = [mu**2,*(v for leg in legs for v in leg)]
        lines.append(' '.join(map(str,vals)))
    output=subprocess.check_output([program],text=True,input='\n'.join(lines)+'\n').splitlines()
    if len(output)!=len(expected):
        raise ValueError('Incomplete run')
    worst=0
    for line,raw in zip(output,expected.values()):
        if raw[0]<=0 or len(line.split())!=len(raw):
            raise ValueError('Incomplete data')
        errors=[abs(a-b)/raw[0] for a,b in zip(map(float,line.split()),raw)]
        if not all(isfinite(e) and e<1.e-10 for e in errors):
            raise ValueError(f'{task} {errors} {raw} {line}')
        worst=max(worst,*errors)
    print(*task,first,worst,flush=True)
    return worst


def check_exports(build):
    """Verify the native order list against all supported host crossings."""
    families = set()
    seen = set()
    with (HERE.parent/'four-point.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            group,*fields = r['sample_selector'].split('.')
            if group in ('leptonic','semileptonic','elastic') or (
                    group=='exchangepair' and not fields[1].startswith('n')):
                families.add(r['family'])
    for family in sorted(families):
        with tempfile.TemporaryDirectory() as tmp:
            project = Path(tmp)/'export'
            subprocess.run([build/'hepcat-loop',HERE.parents[2]/'models',*family.split(),
                            '--spinas',project],check=True,capture_output=True)
            info = json.loads((project/'integration.json').read_text())
        legs = tuple(info['legs'])
        if legs in seen or info['energy_GeV']!=500 or info['maximum_radiated_fraction']!=.04 or (
                info['abs_cos_max']!=.8 or info['widths']!=0 or info['pdf']):
            raise ValueError('Duplicate crossing or different observable for '+family)
        seen.add(legs)
        orders = sorted(order for kind,state,order in TASKS if state==legs)
        if orders!=(['QCD','QED'] if info['real_gluon'] else ['QED']):
            raise ValueError('Different native orders for '+family)
    if seen!={state for _,state,_ in TASKS} or len(seen)!=30 or len(TASKS)!=48:
        raise ValueError('Incomplete charged-current or exchange inventory')
    print('Verified 30 exported reactions against 48 native orders')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--build',type=Path,help='Also generate and inspect the C++ exports')
    args=p.parse_args()
    if args.build:
        check_exports(args.build)
    with tempfile.TemporaryDirectory() as work:
        largest=max(check(Path(work),task,slot) for task in TASKS for slot in (3,4))
        print(f'{len(TASKS)*4} points in two external orders, maximum Born or local interference error {largest:.4g} in Born units')
