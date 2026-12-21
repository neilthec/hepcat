#!/usr/bin/env python3
"""Independent loop-induced null decays with the model 1 charged masses."""
import argparse
import csv
from itertools import product
from math import fsum, isfinite, pi
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-charged-pair-madloop'))
import physical

# Process, loop order and generated loop, R2 and UV counts.
CHANNELS = {
    'ne': ('h > ve ve~', 'QED', (7, 0, 0)),
    'nm': ('h > vm vm~', 'QED', (7, 0, 0)),
    'nl': ('h > vt vt~', 'QED', (7, 0, 0)),
    'aa': ('z > a a', 'QED', (44, 0, 0)),
    'gg': ('z > g g', 'QCD', (12, 6, 0)),
}


def inputs():
    raw = (HERE.parents[2]/'models/vars1.mdl').read_text()
    gs, = [float(line.split('|')[1]) for line in raw.splitlines()
           if line.split('|')[0].strip() == 'GG']
    return dict(physical.inputs(), aS=gs**2/(4*pi))


def export(name):
    process, order, _ = CHANNELS[name]
    script = ['set automatic_html_opening False', 'set auto_update 0',
              'set nb_core 1', 'set output_dependencies external',
              'set ninja None', 'set collier None', 'set gauge Feynman',
              'import model loop_qcd_qed_sm-zero',
              f'generate {process} [noborn={order}]',
              f'output madevent {name} -f', 'quit', '']
    Path(name+'.mg5').write_text('\n'.join(script))
    with Path(name+'.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC', name+'.mg5'], stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    print('Generated', name, flush=True)


def generate(mg, ufo):
    physical.pair.four.prepare(mg.resolve(), ufo.resolve())
    model = Path('MG/models/loop_qcd_qed_sm')
    card = (model/'restrict_with_b_mass_no_widths.dat').read_text()
    # Distinguish the two regulator parameters during restriction.
    values = dict(inputs(), epsUV=1.12, epsIR=1.13)
    (model/'restrict_zero.dat').write_text(physical.set_card(card, values))
    for name in CHANNELS:
        export(name)


def is_scalar(name):
    return CHANNELS[name][0].startswith('h ')


def compile_probe(name):
    process, order, (loops, r2, uv) = CHANNELS[name]
    content = f'0 Born, {loops} loops, {r2} R2, {uv} UV'
    if content not in Path(name+'.log').read_text():
        raise ValueError('Unexpected loop content for '+name)
    folder, = Path(name, 'SubProcesses').glob('PV*')
    source = (folder/'loop_matrix.f').read_text()
    flow = (folder/'compute_color_flows.f').read_text()
    if (f'Process: {process} [ noborn = {order} ]' not in source
            or not re.search(r'DATA IDEN/\s*'+('1' if is_scalar(name) else '6')+'/', source)
            or not all(s in flow for s in ('NLOOPFLOWS=1)', 'NLOOPAMPSO=1)',
                                            'COMMON/ML5_0_0_1_JAMPL/JAMPL'))):
        raise ValueError('Unexpected MadLoop flow or averaging convention')
    quarks = 'MD MU MS MC MB MT'.split()
    leptons = {'ne':'ME','nm':'MM','nl':'MTA'}
    keys = [leptons[name]] if is_scalar(name) else quarks
    if name == 'aa':
        keys.extend(leptons.values())
    numerators = (folder/'coef_construction_1.f').read_text()
    if not all(re.search(r'\bMDL_'+k+r'\b', numerators) for k in keys):
        raise ValueError('Missing massive loop in '+name)
    configs, = (folder/'MadLoop5_resources').glob('*HelConfigs.dat')
    shutil.copyfile(configs, name+'.spins')
    card = Path(name, 'Cards/param_card.dat')
    values = inputs()
    # MadEvent SETPARA reads a compiled card. Match its double and quad
    # representations. The default double card retains only seven digits.
    source = Path(name, 'Source/param_card.inc')
    data = source.read_text()
    for label, value in values.items():
        key = label.upper() if label in ('MU_R', 'aS', 'aEWM1') else 'MDL_'+label.upper()
        for symbol, num in ((key, ('%.17e'%value).replace('e','D')),
                            ('MP__'+key, repr(value)+'_16')):
            data, count = re.subn(r'(?m)^( +'+symbol+' = ).*$', r'\g<1>'+num, data)
            if count != 1:
                raise ValueError('Missing compiled parameter '+symbol)
    source.write_text(data)
    Path(name, 'Source/MODEL/rw_para.o').unlink(missing_ok=True)
    del values['MU_R']  # MadEvent supplies this at run time.
    text = re.sub(r'(# aS) \(Note: .*$', r'\1', card.read_text(), flags=re.M)
    card.write_text(physical.set_card(text, values))
    if any(float(line.split()[2]) for line in text.splitlines() if line.startswith('DECAY ')):
        raise ValueError('Zero widths required')
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod')
    shutil.copyfile(module, folder/module.name)
    driver = (HERE/'decay.f').read_text().replace('@PREFIX@', 'ML5_0_0_1_')
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd, targets in ((Path(name, 'Source'), ['libmodel', 'libdhelas']),
                             (folder, ['check'])):
            subprocess.run(['make', '-j1', *targets], cwd=cwd, check=True, stdout=log,
                           stderr=subprocess.STDOUT)
    return folder


def run(name, folder, scale, angle, mode):
    spins = [tuple(map(int, s.split())) for s in Path(name+'.spins').read_text().splitlines()]
    parents = (0,) if is_scalar(name) else (-1, 0, 1)
    if sorted(spins) != list(product(parents, (-1, 1), (-1, 1))):
        raise ValueError('Missing helicities in '+name)
    path = Path(f'{name}-{scale}-{angle}-{mode}.raw')
    if folder:
        card = Path(name, 'Cards/MadLoopParams.dat')
        text = re.sub(r'(?m)^(#\w+\n)!', r'\1', card.read_text())
        for key, value in dict(MLReductionLib=1, HelicityFilterLevel=0,
                               UseLoopFilter='.FALSE.', WriteOutFilters='.FALSE.',
                               CTModeInit=1, CTModeRun=mode, UseQPIntegrandForCutTools='.TRUE.').items():
            text, count = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+str(value), text)
            if count != 1:
                raise ValueError(key)
        card.write_text(text)
        with path.open('w') as log:
            subprocess.run(['./check'], cwd=folder, input=f'{len(spins)} {angle} {scale}\n',
                           text=True, stdout=log, stderr=subprocess.STDOUT, check=True)
    return path, spins

def check(name, folder, scale, angle, mode, averaged, helicity):
    raw, spins = run(name, folder, scale, angle, mode)
    text = raw.read_text()
    for key, expected in [('MLReductionLib', 1), ('CTModeRun', mode), ('UseLoopFilter', 'F'),
                          ('UseQPIntegrandForCutTools', 'T'), ('HelicityFilterLevel', 0)]:
        if not re.search(r'(?m)^ +> '+key+r'\s*=\s*'+str(expected)+r'\s*$', text):
            raise ValueError('Unexpected '+key+' in '+str(raw))
    p = inputs()
    p['MU_R'] *= scale
    mass = p['MH' if is_scalar(name) else 'MZ']
    expected = [mass, p['MZ'], p['MW'], p['MH'], p['MT'], p['MU_R'], p['aEWM1'], p['aS']]
    settings, = [s for s in text.splitlines() if s.startswith('INPUT')]
    if list(map(float, settings.split()[1:])) != expected:
        raise ValueError('Wrong inputs in '+str(raw))
    common = (name, mass, p['MU_R'], angle, mode)
    answers = [s.split()[1:] for s in text.splitlines() if s.startswith('ANSWER')]
    if [int(s[0]) for s in answers] != [-1, *range(1, len(spins)+1)]:
        raise ValueError('Incomplete event in '+str(raw))
    norms = []
    fixed = []
    for row in answers:
        index, *values, status = row
        if int(status) != 120 or not all(map(isfinite, map(float, values))):
            raise ValueError('Failed reduction in '+str(raw))
        born, sq, sp, dp, *amps = map(float, values)
        if born or sq < 0 or max(map(abs, (sq, sp, dp))) > 1.e-24:
            raise ValueError('Unexpected squared amplitude in '+str(raw))
        if index == '-1':
            total = (sq, sp, dp)
            averaged.writerow((*common, *total))
            continue
        f, a, b = (complex(*amps[i:i+2]) for i in (0, 2, 4))
        norms.append((abs(f), abs(a), abs(b)))
        if max(norms[-1]) > 1.e-12:
            raise ValueError('Unexpected complex amplitude in '+str(raw))
        # The identical factor 1/2 multiplies the two vector channels.
        # Tr(T^a T^b) has squared color norm 2 for the gluon pair.
        k = .5 if name == 'aa' else 1.
        calc = (abs(f)**2, 2*(f.conjugate()*a).real,
                abs(a)**2+2*(f.conjugate()*b).real)
        bound = max(sq, abs(sp), abs(dp), *map(abs, calc))
        if max(abs(k*x-y) for x, y in zip(calc, (sq, sp, dp))) > 1.e-11*bound:
            raise ValueError('Inconsistent color flow in '+str(raw))
        fixed.append((sq, sp, dp))
        h1, h2, h3 = spins[int(index)-1]
        factor = 1 if is_scalar(name) else 2
        helicity.writerow((*common, 2*h1, factor*h2, factor*h3, *amps, sq, sp, dp))
    avg = 1 if is_scalar(name) else 3
    for entries, result in zip(zip(*fixed), total):
        if abs(fsum(entries)/avg-result) > 1.e-11*max(map(abs, entries)):
            raise ValueError('Inconsistent spin sum in '+str(raw))
    return norms


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse', action='store_true', help='rebuild existing MadLoop probes')
    mode.add_argument('--replay', action='store_true', help='repeat checks from raw logs and spin lists')
    args = parser.parse_args()
    if not (args.reuse or args.replay):
        generate(args.mg, args.ufo)
    with open('averaged.csv', 'w') as avg, open('helicity.csv', 'w') as hel:
        writers = [csv.writer(f, lineterminator='\n') for f in (avg, hel)]
        for i, writer in enumerate(writers):
            extra = 'h1 h2 h3 finite_re finite_im single_re single_im double_re double_im '
            writer.writerow(('channel mass mu cosine mode '+(extra if i else '')+
                             'square single_square double_square').split())
        for name in CHANNELS:
            folder = None if args.replay else compile_probe(name)
            norms = []
            for scale, angle, mode in product((1, 2), (.6, -.27), (4, 5)):
                norms.extend(check(name, folder, scale, angle, mode, *writers))
            print(name, len(norms), 'spins. Max finite, single pole and double pole in GeV',
                  *map(max, zip(*norms)), flush=True)


if __name__ == '__main__':
    main()
