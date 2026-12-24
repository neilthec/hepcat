#!/usr/bin/env python3
"""Explicit physical W crossings against independent, fixed-helicity MadLoop."""
import argparse
import csv
import json
import math
from pathlib import Path
import random
import subprocess
import sys

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
CHECKS=ROOT/'tests/checks'
sys.path.insert(0,str(CHECKS/'charged-boson-madloop'))
import boson_pair
import elastic
import virtual

from w_channels import channels, incoming, process

ALL=(9,9,9,9)
LIMIT=2.e-8

def expected_points(legs,grid,args):
    """Generate the requested crossed process directly with MadLoop."""
    fields,key,slots=process(legs)
    initial=' '.join(legs[:2]).lower()
    final=' '.join(legs[2:]).lower()
    symmetry=1+(legs[2]==legs[3])
    name='virtual'
    virtual.physical.pair.generate(name,['import model FullDecays-full',
        f'generate {initial} > {final} QED=2 QCD=0 [virt=QED]'])
    n=elastic.initial(fields)
    spins=elastic.spins(fields)
    folder=virtual.compile_orders(name,boson_pair.COUNTS[key],initial,final,
                                  n*symmetry,len(spins))
    cfg=virtual.matching_card('nu','ne')
    mass=dict(A=0.,Z=cfg['MZ'],h=cfg['MH'],W=cfg['MW'])
    expected=[*(mass[k] for k in fields),cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    raw=virtual.read_orders(name,folder,Path(name+'.raw'),cfg,grid,expected,spins,1)
    for point,rows in raw.items():
        out={}
        tree_error=pole_error=0.
        universal=boson_pair.soft(key,*point,slots=slots)
        for spin,(B,value,pole,double) in rows.items():
            b,d=boson_pair.correction(key,*point,tuple(spin[j] for j in slots),slots=slots)
            # MadLoop applies the final symmetry only to real components.
            # The independent phase readout is upstream of that division.
            B*=symmetry
            value=complex(value.real*symmetry,value.imag)
            pole=complex(pole.real*symmetry,pole.imag)
            ct=d*(2*b)
            P=pole+complex(ct.uv+ct.ir)
            F=value+complex(ct.finite)
            tree_error=max(tree_error,abs(B-float(b*b)))
            pole_error=max(pole_error,abs(P-B*universal))
            out[tuple(2*i for i in spin)]=(B,P.real,P.imag,F.real,F.imag)
        avg=tuple(math.fsum(v)/n for v in zip(*out.values()))
        if not (avg[0]>0 and max(tree_error,pole_error)<=1.e-8*avg[0]):
            raise ValueError(f'Born or analytic soft failure at {point} {tree_error} {pole_error} {avg}')
        out[ALL]=avg
        yield point,out

def exported_points(legs,grid,args):
    # Compile an external client against a fresh HEPCAT SPINAS export.
    project=Path('client').resolve()
    subprocess.run([args.build/'hepcat-loop',ROOT/'models',*incoming(legs),
                    '--require-crossing','--spinas',project],check=True)
    data=json.loads((project/'integration.json').read_text())
    if tuple(data['legs'])!=legs or data['channel']!=''.join(legs):
        raise ValueError('HEPCAT did not export the requested W crossing')
    build=project/'build'
    subprocess.run(['cmake','-S',HERE,'-B',build,'-DCMAKE_BUILD_TYPE=Release',
                    '-DHEPCAT_PROJECT='+str(project),'-DSPINAS_ROOT='+str(args.spinas),
                    '-DHEPCAT_BUILD='+str(args.build)],check=True)
    subprocess.run(['cmake','--build',build,'--target','w-sample'],check=True)
    # The integral library writes a banner to stdout. Keep the numerical table separate.
    subprocess.run([build/'w-sample',ROOT/'models',''.join(legs),'spinas.txt'],
                   input=''.join(f'{e} {z}\n' for e,z in grid),text=True,check=True)
    result={}
    for row in Path('spinas.txt').read_text().splitlines()[1:]:
        e,z,*cols=row.split()
        table=result.setdefault((float(e),float(z)),{})
        spin=tuple(map(int,cols[:4]))
        if spin in table or len(cols)!=9:
            raise ValueError('Repeated or malformed SPINAS record')
        table[spin]=tuple(map(float,cols[4:]))
    if set(result)!=set(grid):
        raise ValueError('Incomplete SPINAS grid')
    return result


def normdiff(computed,expected,normalization):
    x,y,z,u,v=(a-b for a,b in zip(computed,expected))
    if not all(math.isfinite(k) for k in (x,y,z,u,v,normalization)) or normalization<=0:
        raise ValueError('Nonfinite point or invalid normalization')
    return tuple(q/normalization for q in (abs(x),math.hypot(y,z),math.hypot(u,v)))


def run(legs,args):
    if args.points<2 or args.points%2 or not 0<args.cut<1 or not math.isfinite(args.energy):
        raise ValueError('Use an even sample count, finite energy and a central angular cut')
    rng=random.Random(args.seed)
    n=args.points//2
    grid=[(args.energy,args.cut*(2*(j+rng.random())/n-1)) for j in range(n) for _ in range(2)]
    print('Checking',' '.join(legs[:2]),'->',' '.join(legs[2:]),flush=True)
    virtual.decays.prepare(args.mg,args.ufo)
    if args.reference_only:
        actual=None
    else:
        actual=exported_points(legs,grid,args)
    with Path('reference.tsv').open('x') as fp:
        writer=csv.writer(fp,delimiter='\t',lineterminator='\n')
        writer.writerow('energy cosine h1 h2 h3 h4 born ir_re ir_im finite_re finite_im'.split())
        refs={}
        for point,table in expected_points(legs,grid,args):
            refs[point]=table
            for spin,values in sorted(table.items()):
                writer.writerow((*point,*spin,*values))
    if set(refs)!=set(grid):
        raise ValueError('Incomplete independent MadLoop grid')
    if args.reference_only:
        return
    with Path('points.tsv').open('x') as fp:
        writer=csv.writer(fp,delimiter='\t',lineterminator='\n')
        writer.writerow('index process energy cosine projections max_born max_pole max_finite'.split())
        peak=0.
        for point,expected in refs.items():
            samples=actual[point]
            if set(expected)!=set(samples):
                raise ValueError('Missing physical helicity')
            errors=[normdiff(samples[spin],value,expected[ALL][0]) for spin,value in expected.items()]
            worst=tuple(map(max,zip(*errors)))
            peak=max(peak,*worst)
            label=' '.join(legs[:2])+' -> '+' '.join(legs[2:])
            writer.writerow((args.index,label,*point,len(errors)-1,*worst))
    if not peak<LIMIT:
        raise ValueError(f'W point validation discrepancy {peak}')
    print('MadLoop virtual comparison, maximum error over the Born average',peak)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('index',choices=range(26),type=int,nargs='?')
    parser.add_argument('--list',action='store_true')
    for flag in ('mg','ufo','spinas','build'):
        parser.add_argument('--'+flag,type=Path)
    parser.add_argument('--points',type=int,default=16)
    parser.add_argument('--seed',type=int,default=290187)
    parser.add_argument('--energy',type=float,default=500.)
    parser.add_argument('--cut',type=float,default=.8)
    parser.add_argument('--reference-only',action='store_true')
    args=parser.parse_args()
    cases=list(channels())
    if len(cases)!=26 or len(set(cases))!=26:
        raise ValueError('Incomplete W crossings')
    if args.list:
        for index,legs in enumerate(cases):
            print(index,*legs[:2],'->',*legs[2:],*process(legs))
    else:
        if args.index is None or not args.mg or not args.ufo:
            parser.error('Index, --mg and --ufo required')
        if not args.reference_only and not (args.build and args.spinas):
            parser.error('Supply --build and --spinas to compare a fresh export')
        for key in ('mg','ufo','spinas','build'):
            if getattr(args,key):
                setattr(args,key,getattr(args,key).resolve(strict=True))
        run(cases[args.index],args)
