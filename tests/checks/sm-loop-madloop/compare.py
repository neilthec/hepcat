"""Check HEPCAT against freshly evaluated MadLoop matrix elements, without event cuts."""
import argparse
import csv
import ctypes as ct
from itertools import product
import math
import os
from pathlib import Path
import subprocess

from generate import CASES, FERMIONS, HERE

MODELS = HERE.parents[2]/'models'
ALPHA = 1/132.507
ALPHAS = .118
MW, MZ = 80.41900244575616, 91.188
VEV = 2*MW*math.sqrt(1-(MW/MZ)**2)/math.sqrt(4*math.pi*ALPHA)
MASSES = (100, 125, 160, 200, 340, 400, 800)
ANGLES = ((100,.6), (100,0.), (100,-.35), (100,.8), (400,.3))
H_ANGLES = ((300,.6), (300,0.), (300,-.35), (300,.8), (400,.6))
V_ANGLES = ((250,.6), (250,0.), (250,-.35), (250,.8), (400,.3))


def momenta(name, energy, z):
    """Return the incoming momenta first, all with positive energies."""
    h = energy/2
    if CASES[name][1] == FERMIONS:
        p = h*(1-(MZ/energy)**2) if name == 'za' else h
        return [energy-p,0,0,p, p,0,0,-p, energy,0,0,0]
    masses = {'zz': MZ, 'ww': MW, 'hh': 125.}
    if name[2:4] in masses:
        p, e4 = math.sqrt(h*h-masses[name[2:4]]**2), h
    else:
        p = e4 = h*(1-(MZ/energy)**2) if name == 'ggza' else h
    x = p*math.sqrt(1-z*z)
    return [h,0,0,h, h,0,0,-h, energy-e4,x,0,p*z, e4,-x,0,-p*z]


def helicities(name):
    signs = (-1,1)
    options = {'a':signs, 'g':signs, 'z':(-1,0,1), 'w':(-1,0,1), 'h':(0,)}
    labels = name[:4]
    if len(labels) == 2:
        labels += 'h'
    return list(product(*(options[leg] for leg in labels)))


def madloop(name, vectors, mh, spins, log):
    directory, = Path(name).glob('SubProcesses/PV*')
    config, = (directory/'MadLoop5_resources').glob('*HelConfigs.dat')
    # MG5 3.8.1 enumerates W- in reverse spin order. Match actual labels.
    labels = [tuple(map(int, x.split())) for x in config.read_text().splitlines()]
    if sorted(labels) != spins:
        raise RuntimeError('Unexpected MadLoop helicity labels')
    data = ' '.join(map(str, (len(spins), mh, MW, *vectors)))+'\n'
    process = subprocess.run(['./check'], input=data, cwd=directory, text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log.write(data+process.stdout)
    process.check_returncode()
    rows = []
    for line in process.stdout.splitlines():
        if not line.startswith('ANSWER'):
            continue
        _, index, *values, status = line.split()
        born, finite, single, double, real, imag = map(float, values)
        if (int(index) != (len(rows) or -1) or int(status) != 120 or born != 0
                or not all(math.isfinite(float(v)) for v in values) or finite < 0):
            raise RuntimeError(f'{name} failed at {data}{line}')
        rows.append((finite, single, double, complex(real,imag)))
    if len(rows) != 1+len(spins) or rows[0][0] <= 0:
        raise RuntimeError(f'{name} incomplete event at {data}')
    # The crossed Z in the initial state has three spin states.
    average = 6 if name == 'za' else 4
    if abs(sum(r[0] for r in rows[1:])/average - rows[0][0]) > 1e-10*rows[0][0]:
        raise RuntimeError(f'{name} MadLoop spin sum failed')
    ordered = dict(zip(labels, rows[1:]))
    return [rows[0]]+[ordered[h] for h in spins]


def higgs(engine, name, mh, spins):
    command = [engine, MODELS, name, *map(str,(mh,MW,MZ,VEV,ALPHA,ALPHAS,*FERMIONS)), '--amplitude']
    square, width, real, imag = map(float, subprocess.check_output(command,text=True).split())
    if not all(math.isfinite(v) for v in (square,width,real,imag)) or min(square,width)<=0:
        raise ValueError('Invalid HEPCAT decay')
    amplitude = complex(real,imag)
    return square, [amplitude if h==k else 0j for h,k,_ in spins]


def scattering(library, name, vectors):
    d, ptr = ct.c_double, ct.POINTER(ct.c_double)
    inputs = [os.fsencode(MODELS), (d*16)(*vectors), ALPHA, ALPHAS, (d*6)(*CASES[name][1])]
    types = [ct.c_char_p, ptr, d, d, ptr]
    if name in ('ggza','ggzz','ggww','gghh'):
        inputs.extend([MZ, MW])
        types.extend([d, d])
    if name in ('ggzz','ggww','gghh'):
        inputs.append(125.)
        types.append(d)
    api = 'hepcat_gg_'+name[2:4]
    total, individual = getattr(library, api), getattr(library, api+'_helicities')
    total.restype, total.argtypes = d, types
    individual.restype, individual.argtypes = ct.c_int, types+[ptr]
    output = (d*len(helicities(name)))()
    averaged = total(*inputs)
    if individual(*inputs, output) or not all(math.isfinite(x) and x>=0 for x in (*output,averaged)):
        raise ValueError('HEPCAT scattering failed')
    return 256*averaged, list(output)


def compare(name, args, csvfile):
    decay = CASES[name][1] == FERMIONS
    denominator = CASES[name][2]
    if decay:
        cases = [(mh, None) for mh in MASSES]
    elif name.startswith('ggaa'):
        cases = ANGLES
    else:
        cases = H_ANGLES if name == 'gghh' else V_ANGLES
    spins = helicities(name)
    if not decay and not args.reference_only:
        library = ct.CDLL(str(args.provider.resolve()))
    worst_sum = worst_fixed = worst_pole = 0.
    for energy,z in cases:
        p = momenta(name,energy,z)
        with Path(f'{name}-{energy}-{z}.txt').open('w') as log:
            rows = madloop(name,p,energy if decay else 125,spins,log)
        # Undo MadLoop's IDEN (including 2! when appropriate) to get the
        # fully summed square. The fixed-helicity call removes spin averaging.
        summed = rows[0][0]*denominator
        if args.reference_only:
            csvfile.writerow([name,energy,z,summed])
            print(f'{name} MadLoop only   {energy} GeV   cos={z}   sum={summed}', flush=True)
            continue
        if decay:
            computed, fixed = higgs(args.engine, name, energy, spins)
            # The crossed HELAS polarization convention gives one common
            # minus sign. MadLoop factors out Tr(Ta Tb), HEPCAT delta_ab.
            reference = [r[3]/(-2 if name=='gg' else -1) for r in rows[1:]]
            error = max(abs(a-b) for a,b in zip(fixed,reference))/max(map(abs,reference))
        else:
            computed, fixed = scattering(library,name,p)
            reference = [r[0]*denominator/4 for r in rows[1:]]
            error = max(abs(a-b) for a,b in zip(fixed,reference))/max(reference)
        relative = abs(computed-summed)/summed
        poles = max(abs(r[i]) for r in rows for i in (1,2))/rows[0][0]
        csvfile.writerow([name,energy,z,summed,computed,relative,error,poles])
        worst_sum = max(worst_sum,relative)
        worst_fixed = max(worst_fixed,error)
        worst_pole = max(worst_pole,poles)
        if max(relative,error,poles) > 1e-8:
            raise RuntimeError(f'{name} mismatch at {energy}, {z} (sum {relative}, fixed {error}, poles {poles})')
    if args.reference_only:
        return
    print(f'{name}   {len(cases)} sums   {len(cases)*len(spins)} helicities   '
          f'max relative errors   sum {worst_sum:.4g}   '
          f'{"amplitude" if decay else "square"} {worst_fixed:.4g}   poles {worst_pole:.4g}', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--engine', type=Path, help='hepcat-sm-loop executable')
    parser.add_argument('--provider', type=Path, help='libhepcat_sm_scattering shared library')
    channels = [c for c in CASES if c!='ggzzbare']
    parser.add_argument('--reference-only', action='store_true',
                        help='Run MadLoop alone. This does not compare HEPCAT.')
    parser.add_argument('--cases', nargs='+', choices=CASES, default=channels)
    args = parser.parse_args()
    for case in args.cases:
        if args.reference_only:
            continue
        if case not in channels:
            parser.error('ggzzbare is a diagnostic with --reference-only')
        required = args.engine if CASES[case][1] == FERMIONS else args.provider
        if not required or not required.is_file():
            parser.error(f'Provide the executable or shared library needed for {case}')
    output = 'madloop-only.csv' if args.reference_only else 'comparison.csv'
    with Path(output).open('w',newline='') as file:
        table = csv.writer(file)
        header = ['channel','energy_GeV','cos_theta','MadLoop_sum']
        if not args.reference_only:
            header.extend(['HEPCAT_sum','relative_sum','fixed_error','pole_ratio'])
        table.writerow(header)
        for case in args.cases:
            compare(case,args,table)
