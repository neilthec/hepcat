#!/usr/bin/env python3
"""Build the native MadGraph integrand from standalone MG or a verified local cache."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parent / 'results/qed-mc/shared/mg'
RUNTIME = HERE.parents[1] / 'source/internal/export/madgraph-runtime.py'
FAMILIES = {f'{n}-{k}': 'ee'*k+'A'*(n-2*k) for n in range(4, 10) for k in range(1, n//2+1)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def generate(mg, tag, work):
    n, k = map(int, tag.split('-'))
    config = dict(MadGraphDirectory=str(mg), MadGraphModel='sm-full',
                  PhysicalPDGs=[11, -11]*k+[22]*(n-2*k), AllowedParticlePDGs=[11, 22],
                  Masses=[.0005]*(2*k)+[0.]*(n-2*k), MassParameterPDGs={'Me': [11]},
                  Parameters=[dict(Name='Me', Value=.0005), dict(Name='EE', Value=.31333)],
                  OptimizationLevel=2 if n < 8 else 0,
                  JampSplit=128 if n >= 8 else 0, TimeConstraint=3600)
    cfg = work/'config.json'
    cfg.write_text(json.dumps(config, indent=2)+'\n')
    subprocess.run([sys.executable, RUNTIME, '--config', cfg, '--output', work],
                   cwd=work, env=dict(os.environ, MAKEFLAGS='-j1', PYTHONDONTWRITEBYTECODE='1'), check=True)
    receipt = json.loads((work/'result.json').read_text())
    if receipt['Status'] != 'READY' or receipt['HelicityStates'] != 2**n:
        raise ValueError('Incomplete helicity coverage for '+tag)
    library = Path(receipt['Library'])
    card = work/'process/Cards/param_card.dat'
    command = [s for s in (work/'generate.mg5').read_text().splitlines() if s.startswith('generate ')]
    return dict(library=str(library), card=str(card), process_command=command,
                sha256_library=sha(library), sha256_card=sha(card),
                sha256_ident=sha(card.parent/'ident_card.dat'),
                diagrams=receipt['DiagramCount'], version=receipt['MadGraphVersion'])


def install(tag, base, record, target):
    n, k = map(int, tag.split('-'))
    # Each extra pair labels a new fermion line. Distributing the labeled
    # photon insertions gives k! (n+k-3)! / (2k-1)! connected QED trees.
    expected_count = math.factorial(k)*math.factorial(n+k-3)//math.factorial(2*k-1)
    count = record.get('diagrams')
    if count is None:
        plan = base / 'recycle' / ('plan-'+tag)
        if sha(plan) != record['sha256_plan']:
            raise ValueError('Changed diagram list for '+tag)
        count = int(plan.read_text().splitlines()[0].split()[1])
    if count != expected_count:
        raise ValueError(f'Wrong number of QED diagrams for {tag}: {count}')
    command, = record['process_command']
    generated = command.split('/')[0].split()
    expected = ['e-', 'e+']*(k-1) + ['a']*(n-2*k)
    if generated[:4] != ['generate', 'e-', 'e+', '>'] or sorted(generated[4:]) != sorted(expected):
        raise ValueError(f'Unexpected native process for {tag}')
    # Match by species and occurrence, including opposite charge orderings.
    order = [0, 1]
    for particle in generated[4:]:
        index = expected.index(particle)
        order.append(2+index)
        expected[index] = None

    private = target/'native'/tag
    private.mkdir(parents=True, exist_ok=True)
    library = base/record['library']
    card = base/record['card']
    local = dict(process_command=[command], diagrams=count, version=record.get('version'))
    for field, source in [('library', library), ('card', card), ('ident', card.parent/'ident_card.dat')]:
        digest = record['sha256_'+field]
        if sha(source) != digest:
            raise ValueError(f'Changed {field} for {tag}')
        dest = private/source.name
        if source.resolve()!=dest.resolve():
            shutil.copyfile(source, dest)
        if sha(dest) != digest:
            raise ValueError(f'Failed to copy {field} for {tag}')
        local[field] = str(dest.relative_to(target/'native'))
        local['sha256_'+field] = digest
    text = card.read_text()
    for key, index, value in [('me', 11, .0005), ('yme', 11, .0005),
                              ('aewm1', 1, 4*math.pi/.31333**2)]:
        text, changed = re.subn(rf'(?im)^ +{index} +[^ ]+ +# +{key} *$',
                                f'  {index} {value:.17g} # {key}', text)
        if changed != 1:
            raise ValueError(f'Expected one {key} for {tag}')
    if any(float(line.split()[2]) for line in text.splitlines() if line.startswith('DECAY')):
        raise ValueError(f'Expected zero widths for {tag}')
    params = target/f'card-{tag}.dat'
    params.write_text(text)
    (target/f'mg-{tag}.txt').write_text(
        'native/'+local['library']+'\n'+' '.join(map(str, order))+'\n')
    return local, dict(local, order=order, card_in_use=params.name, sha256_card_in_use=sha(params))


def prepare(base, mg, target, tags):
    target.mkdir(parents=True, exist_ok=True)
    native = target/'native'
    records = json.loads((base/'provenance.json').read_text())['processes'] if base else {}
    if mg and (native/'provenance.json').exists():
        raise ValueError('Use a fresh --out directory to regenerate native MadGraph references.')
    prepared, local = {}, {}
    for tag in tags:
        label = FAMILIES[tag]
        if mg:
            with tempfile.TemporaryDirectory(dir=target, prefix='generate-'+tag+'-') as tmp:
                source = Path(tmp)
                record = generate(mg, tag, source)
                local[label], prepared[tag] = install(tag, source, record, target)
        else:
            local[label], prepared[tag] = install(tag, base, records[label], target)
    if base != native:
        (native/'provenance.json').write_text(json.dumps({'processes': local}, indent=2)+'\n')
    (target/'references.json').write_text(json.dumps(prepared, indent=2)+'\n')
    subprocess.run(['c++', '-std=c++17', '-O3', str(HERE/'shared_mg.cpp'), '-ldl',
                    '-o', str(target/'shared_mg')], check=True)
    print('Prepared', len(prepared), 'independent native MG processes')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('reference', nargs='?', type=Path, help='local directory containing provenance.json')
    group.add_argument('--madgraph', type=Path, help='MG5 installation for a fresh standalone build')
    parser.add_argument('--out', type=Path, default=DEFAULT)
    parser.add_argument('--family', choices=FAMILIES, action='append', help='repeat to select families')
    args = parser.parse_args()
    prepare(args.reference and args.reference.resolve(), args.madgraph and args.madgraph.resolve(),
            args.out.resolve(), args.family or FAMILIES)
