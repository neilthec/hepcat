"""Independent MadLoop and MadGraph comparison of a radiative host observable.

The generator and HELAS trees run only here, after the SPINAS integration.
The external matrix elements are integrated with the specified veto or jet
measurement. These are not the defaults of an inclusive MadFKS run.
"""
import csv
import json
import ctypes
import math
from pathlib import Path
import subprocess
import sys

from sm_measurement import radiation_probes
import tempfile

CHECKS = Path(__file__).resolve().parents[2] / 'tests/checks'


def add_options(p):
    p.add_argument('--reference-points', type=int, default=32,
                   help='Even number of independent MadLoop angles for a radiative rate')
    p.add_argument('--reference-seed', type=int, help='Optional MadLoop angular seed')
    p.add_argument('--reference-real-seed', type=int, help='Optional MadGraph veto integration seed')
    p.add_argument('--reference-samples', type=int, default=1024,
                   help='MadGraph real samples per angle for a radiation veto')


def seeds(args, data, default):
    angle = args.reference_seed if args.reference_seed is not None else default
    if not 0 <= angle < 2**32:
        raise ValueError('The MadLoop seed must be an unsigned 32-bit integer')
    if data['provider'] == 'four_gluon':
        if args.reference_real_seed is not None:
            raise ValueError('Use --reference-seed for jets. The real seed is derived and recorded.')
        return angle, None
    real = args.reference_real_seed if args.reference_real_seed is not None else angle+32117
    if real < 0:
        raise ValueError('The real-emission seed must be nonnegative')
    return angle, real


def annihilation_grid(data, virtual, out):
    """Transform an independent boson-beam MadLoop grid before the veto.

    The raw coefficients have no final-state divisor. Reconstruct the
    inverse ordering and beam averages independently of the SPINAS map.
    The real trees and the soft integral use the requested physical order.
    """
    source = data['boson_inverse']['source']
    target = data['legs']
    charge = {'A':'A','h':'h','Z':'Z','W+':'W-','W-':'W+'}
    reverse = [x[0].swapcase()+x[1:] for x in source[2:]]+[charge[x] for x in source[:2]]
    sign = 1
    for start in (0,2):
        pair = reverse[start:start+2]
        if pair != target[start:start+2]:
            if pair[::-1] != target[start:start+2]:
                raise ValueError("Inconsistent MadLoop annihilation beams")
            sign *= -1
    boson = {'A':2,'h':1,'Z':3,'W+':3,'W-':3}
    colored = target[0].lower() in set('udcsbt')
    states = [6 if colored else (1 if x.lower().startswith('n') else 2) for x in target[:2]]
    average = boson[source[0]]*boson[source[1]]/math.prod(states)
    path = virtual/'virtual.csv'
    out.mkdir(exist_ok=True)
    (out/'source-virtual.csv').write_bytes(path.read_bytes())
    with path.open() as f:
        rows = list(csv.DictReader(f))
    if not rows or any(r['process']!=''.join(source[:2]) or r['field']!=source[2] for r in rows):
        raise ValueError("Unexpected source MadLoop virtual process")
    with path.open('w') as f:
        w = csv.DictWriter(f,fieldnames=[*rows[0],'color12','color34'],lineterminator='\n')
        w.writeheader()
        for row in rows[::sign]:
            row.update(process=''.join(target[:2]),field=''.join(target[2:]),
                       cosine=sign*float(row['cosine']))
            for key in ('born','ew_single','ew_finite','qcd_single','qcd_finite'):
                row[key] = average*float(row[key])
            row.update(color12=(-4*row['born']/3 if colored else 0.),color34=0.)
            w.writerow(row)


def run(args, data, out, seed):
    seed, real_seed = seeds(args, data, seed)
    angles, samples = args.reference_points, args.reference_samples
    if angles < 4 or angles % 2 or samples < 2:
        raise ValueError('Supply an even number of at least four angles and at least two real draws')
    inputs = (args.output/'inputs.json').resolve()
    out = out.resolve()
    def invoke(script, *extra):
        subprocess.run([sys.executable, '-B', CHECKS/script, '--output', out, *extra], check=True)

    mg = ['--mg', args.madgraph.resolve(), '--ufo', args.native_ufo.resolve()]
    common = ['--points', str(angles), '--seed', str(seed)]
    if data['provider'] == 'four_gluon':
        invoke('gluon-elastic-madloop/compare.py', *mg, *common, '--inputs', inputs)
        return
    common += ['--energy', str(data['energy_GeV']), '--cut', str(data['abs_cos_max'])]
    with tempfile.TemporaryDirectory(prefix='virtual-', dir=out.parent) as tmp:
        virtual = Path(tmp)/'reference'
        provider = data['provider']
        legs = data['legs']
        transfer = {'neutral_transfer':'nu-transfer', 'weak_transfer':'weak-transfer',
                    'boson_transfer':'compton','quark_leptons':'quark-leptons'}
        if provider=='gluon_quark' and ('_' in data['channel'] or 'boson_inverse' in data):
            transfer[provider]='compton-g'
        if provider=='boson_transfer' and any(b in ('W+','W-') for b in (legs[0],legs[2])):
            transfer[provider]='compton-w'
        if provider=='charged_boson' and (legs[2:]!=['W+','W-'] or legs[:2]!=sorted(legs[:2])):
            transfer[provider]='w-transfer'
        if (provider == 'quark_pair' and legs[:2] == legs[2:] and
                (legs[0] == legs[1] or legs[0].lower() != legs[1].lower())):
            # Identical-flavor q qbar scattering remains an annihilation project.
            transfer[provider] = 'quark-transfer'
        if provider in transfer:
            script = CHECKS.parent/'SM-1-loop-inventory/scattering'/transfer[provider]/'virtual.py'
            options = [*mg, '--inputs', inputs]
        elif provider in ('boson_pair', 'charged_boson', 'gluon_quark'):
            kind = 'gluon' if provider == 'gluon_quark' else 'boson'
            script = CHECKS/f'sm-{kind}-madloop-mc.py'
            source = data.get('boson_inverse',{}).get('source',data['legs'])
            options = [*mg, '--channel', ''.join(source[:2]), '--field', source[2]]
        else:
            script = CHECKS/'sm-four-fermion-madloop.py'
            # This script reads the physical crossing from the manifest alone.
            (Path(tmp)/'integration.json').write_text(inputs.read_text())
            options = ['--project', tmp, '--reference-only', '--madgraph', mg[1], '--native-ufo', mg[3]]
        subprocess.run([sys.executable, '-B', script, *options, *common, '--output', virtual], check=True)
        if 'boson_inverse' in data and provider!='gluon_quark':
            annihilation_grid(data,virtual,out)
        invoke('sm-radiation-reference.py', *mg, '--inputs', inputs,
               '--virtual', virtual/'virtual.csv', '--samples', str(samples), '--seed', str(real_seed))
        (out/'virtual.csv').write_bytes((virtual/'virtual.csv').read_bytes())
    (out/'sampling.json').write_text(json.dumps(dict(angles=angles, angle_seed=seed,
        real_per_angle=samples, real_seed=real_seed), indent=2)+'\n')
    check_points(args.output, out, angles, data)


def check_points(directory, out, count, data):
    location = Path((directory/'provider/build/location').read_text().strip()).resolve(strict=True)
    if not location.is_relative_to(directory.resolve()):
        raise ValueError('The event library must belong to this host integration')
    lib = ctypes.CDLL(str(location))
    ptr = ctypes.POINTER(ctypes.c_double)
    coeff = lib.hc_coefficients
    coeff.argtypes = [ctypes.c_double, ptr]
    radiate = lib.hc_radiation_check
    radiate.argtypes = [ctypes.c_double]*4 + [ctypes.c_int, ptr]
    worst = 0.
    def record(label, z, fraction, value, ref, norm):
        nonlocal worst
        delta = abs(value-ref)/norm
        writer.writerow([label, z, fraction, value, ref, delta])
        if not (math.isfinite(delta) and norm > 0 and delta < 1.e-7):
            raise ValueError(f'{label} comparison failed at {z}, {fraction}. Inspect {out}/points.tsv')
        worst = max(worst, delta)

    with (out/'points.tsv').open('w') as report:
        writer = csv.writer(report, delimiter='\t', lineterminator='\n')
        writer.writerow(['term', 'cosine', 'fraction', 'spinas', 'reference', 'normalized_error'])
        with (out/'integrand.csv').open() as stream:
            rows = list(csv.DictReader(stream))
        if len(rows) != count:
            raise ValueError('Incomplete virtual grid')
        for row in rows:
            z = float(row['cosine'])
            x = (ctypes.c_double*7)()
            if coeff(z, x):
                raise ValueError(f'Virtual callback failed at {z}')
            for j,key in enumerate(('born','virtual','pole','soft','integrated_pole')):
                record(key, z, '', x[j], float(row[key]), float(row['born']))
        with (out/'real.tsv').open() as stream:
            real = list(csv.DictReader(stream, delimiter='\t'))
        angles, fractions = radiation_probes(data)
        expected = {(z, b, w) for b in (['A','G'] if data['real_gluon'] else ['A'])
                    for z in angles for w in fractions}
        for row in real:
            z, w, label = float(row['z']), float(row['fraction']), row['boson']
            expected.remove((z, label, w))
            r = (ctypes.c_double*3)()
            if radiate(z, w, .32, 1.78, int(label=='G'), r):
                raise ValueError(f'Real callback failed at {z}, {w}')
            value = float(row['real'])
            record('real '+label, z, w, r[0], value, value)
        if expected:
            raise ValueError('Missing real-emission probes')
    print(f'Checked {count} virtual and {len(real)} real points. Largest normalized difference {worst:.3g}.')


def result(native):
    with (native/'rates.tsv').open() as f:
        row, = csv.DictReader(f, delimiter='\t')
    value, error = float(row['value_pb']), float(row['error_pb'])
    count = int(row['angles'])
    if not (math.isfinite(value) and math.isfinite(error) and error > 0 and count >= 4
            and count % 2 == 0 and int(row['real_per_angle']) > 0):
        raise ValueError('Invalid MadLoop and MadGraph integration record')
    return value, error, count
