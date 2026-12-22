#!/usr/bin/env python3
"""Independent MadLoop virtual Monte Carlo for model-1 bosonic beams.

Only the renormalized virtual correction and its poles are integrated here.
Add the independent real-emission subtraction with the same angular cuts
before interpreting the result as an NLO cross section. See
sm-boson-madloop-mc.md. No HEPCAT result enters this calculation.
"""
import argparse
import csv
import fcntl
import json
import math
import os
from pathlib import Path
import random
import shutil
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
for source in ('neutral-charged-madloop', 'charged-current-boson-madloop'):
    sys.path.insert(0, str(HERE/source))
import fermions
import charged_final
import boson_pair
import elastic
import virtual

PB = 389379338.
COLUMNS = 'born ew_single ew_finite qcd_single qcd_finite'.split()


def channels():
    for pair in charged_final.PROCESSES:
        for slot in charged_final.SLOTS:
            for field in virtual.FIELDS[slot]:
                yield pair, field, 'neutral', slot, pair+slot
    for pair in fermions.PROCESSES:
        for slot in fermions.sectors(pair):
            for field in fermions.fields(pair, slot):
                yield pair, field, 'charged', slot, fermions.process_name(pair, slot)
    for name in boson_pair.SLOTS:
        yield name[:2].replace('WW','W+W-'), 'W+', 'vector', None, name


def masses(pair, field):
    cfg = virtual.physical.inputs()
    def fermion(f):
        return 0. if f.startswith('n') else cfg[virtual.MASS[f]]
    species = dict(A=0., h=cfg['MH'], Z=cfg['MZ'], W=cfg['MW'])
    if field == 'W+':
        return [species[b] for b in pair.replace('W+', 'W').replace('W-', 'W')+'WW']
    if pair.startswith('W'):
        bosons, f, g, sign = fermions.channel(pair,field)
        final = [fermion(f), fermion(g)]
        if sign < 0:
            final.reverse()
        return [*(species[b] for b in bosons), *final]
    return [*(species[b] for b in pair), fermion(field), fermion(field)]


def grid(args):
    rng = random.Random(args.seed)
    strata = args.points//2
    # Two independent draws in each equal-width stratum allow a direct
    # variance estimate without assuming anything about the angular shape.
    return [(args.energy,args.cut*(2*(j+rng.random())/strata-1))
            for j in range(strata) for _ in range(2)]


def averaged(case, points, reuse):
    pair, field, mode, slot, name = case
    if reuse:
        folder, = Path(name,'SubProcesses').glob('P*_*')
        if not (folder/'check_dual_shell').is_file():
            raise ValueError('Missing compiled probe for '+name)
    elif mode == 'vector':
        elastic.export(name)
        folder = elastic.compile_probe(name,boson_pair.COUNTS[name])
    elif mode == 'charged':
        fermions.export(pair,slot)
        folder = fermions.compile_probe(pair,slot,fermions.COUNTS[name])
    else:
        virtual.export(pair,slot)
        folder = virtual.compile_probe(pair,slot,charged_final.COUNTS[name])
    yield from reduce_points(case, points, folder)


def reduce_points(case, points, folder):
    pair, field, mode, slot, name = case
    # Replace only the point sets in these isolated validation drivers.
    # Their shell restoration, subtraction and spin checks remain active.
    if mode == 'vector':
        elastic.POINTS = points
        raw = elastic.combine(name,folder,boson_pair.correction,boson_pair.soft)
        table = {('ew',E,z):value for (E,z),value in raw.items()}
    else:
        virtual.points = lambda _: points
        driver = fermions if mode == 'charged' else virtual
        table = driver.combine(pair,slot,field,folder)
    for E,z in points:
        values = []
        for order in virtual.sectors(slot):
            spins, avg, control = table[order,E,z]
            if not (spins and avg[0] > 0 and all(map(math.isfinite,avg)) and
                    all(math.isfinite(x) and abs(x) <= 1.e-9 for x in control)):
                raise ValueError(f'Failed tree, spin or pole check at {E},{z}: {control}')
            if not values:
                values.append(avg[0])
            elif not math.isclose(values[0],avg[0],rel_tol=1.e-10):
                raise ValueError('Incompatible Born projections at different coupling orders')
            values.extend((avg[1],avg[3]))
        if len(values) == 3:
            values.extend((0.,0.))
        yield values


def measure(energy,cut,m):
    def k(a,b):
        if not energy > a+b:
            raise ValueError('Closed two-body threshold')
        return math.sqrt((energy-a-b)*(energy+a+b)*(energy-a+b)*(energy+a-b))/(2*energy)
    return 2*cut*PB*k(*m[2:])/k(*m[:2])/(32*math.pi*energy**2)


def statistics(values, weight):
    total = math.fsum(values)/len(values)
    error = math.sqrt(math.fsum((x-y)**2 for x,y in zip(values[::2],values[1::2])))/len(values)
    return weight*total, weight*error


def main(channels=channels, masses=masses, averaged=averaged, n=109, columns=COLUMNS,
         description=__doc__, default_channel='AA', default_field='m'):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('--mg', type=Path)
    parser.add_argument('--ufo', type=Path)
    parser.add_argument('--channel', default=default_channel, help='Physical initial states, e.g. AZ, W-A, W+W-')
    parser.add_argument('--field', default=default_field, help='First outgoing particle, e.g. m, t, Ne or W+')
    parser.add_argument('--energy', type=float, default=500.)
    parser.add_argument('--cut', type=float, default=.8)
    parser.add_argument('--points', type=int, default=32)
    parser.add_argument('--seed', type=int, default=290187)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--keep', action='store_true',help='Keep private MG build for subsequent checks')
    parser.add_argument('--reuse', action='store_true', help='Use a compiled probe in the chosen work directory')
    parser.add_argument('--work', type=Path, help='Use a persistent private build directory, one run at a time')
    parser.add_argument('--list', action='store_true')
    args = parser.parse_args()
    cases = list(channels())
    if len(cases) != n or len({c[:2] for c in cases}) != n:
        raise ValueError('Inconsistent boson-beam inventory')
    if args.list:
        for pair, field, _, _, name in cases:
            print(pair,field,name)
        return
    if args.points < 2 or args.points%2 or not 0 < args.cut < 1 or not math.isfinite(args.energy):
        parser.error('Use an even sample count, a finite energy and a cut strictly between 0 and 1')
    if not args.output or (not args.reuse and not (args.mg and args.ufo)):
        parser.error('Supply --output with --mg and --ufo, or --reuse')
    matches = [c for c in cases if c[:2] == (args.channel,args.field)]
    if len(matches) != 1:
        parser.error('Choose an incident pair and first final field from --list')
    case = matches[0]
    m = masses(*case[:2])
    normalization = measure(args.energy,args.cut,m)
    points = grid(args)
    start = Path.cwd()
    dest = args.output.resolve()
    work = args.work.resolve() if args.work else dest/'work'
    dest.mkdir(parents=True, exist_ok=args.reuse)
    for file in ('virtual.csv','rates.csv','inputs.json'):
        if (dest/file).exists():
            parser.error('Use a fresh output directory to preserve earlier results')
    if not args.reuse:
        source = args.mg.resolve(strict=True), args.ufo.resolve(strict=True)
        work.mkdir(parents=True)
    # MadLoop writes parameter cards and other local files during evaluation.
    # Concurrent --reuse of the same build would mix phase-space samples.
    handle = os.open(work,os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(handle,fcntl.LOCK_EX | fcntl.LOCK_NB)
        os.chdir(work)
        if not args.reuse:
            virtual.decays.prepare(*source)
        rows = list(averaged(case,points,args.reuse))
        if (len(rows) != args.points or any(len(row)!=len(columns) or
                not all(map(math.isfinite,row)) for row in rows)):
            raise ValueError('Incomplete MadLoop scan')
        mu = virtual.physical.inputs()['MZ']
        with (dest/'virtual.csv').open('x') as out:
            writer = csv.writer(out,lineterminator='\n')
            writer.writerow(['process','field','energy','cosine','mu',*columns])
            writer.writerows([*case[:2],E,z,mu,*row] for (E,z),row in zip(points,rows))
        with (dest/'rates.csv').open('x') as out:
            writer = csv.writer(out,lineterminator='\n')
            writer.writerow(['component','value_pb','sampling_error_pb'])
            for name, vals in zip(columns,zip(*rows)):
                result = statistics(vals,normalization)
                writer.writerow([name,*result])
                print(name,*result,flush=True)
        with (dest/'inputs.json').open('x') as out:
            json.dump(dict(channel=args.channel,field=args.field,energy=args.energy,cut=args.cut,
                           points=args.points,seed=args.seed,masses=m,normalization_pb=normalization,
                           parameters=virtual.physical.inputs(),strong_coupling=virtual.GS),out,indent=2)
    finally:
        os.chdir(start)
        os.close(handle)
    if not (args.keep or args.reuse or args.work):
        shutil.rmtree(work)


if __name__ == '__main__':
    main()
