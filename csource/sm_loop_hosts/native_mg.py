#!/usr/bin/env python3
"""Integrate native SM MadLoop matrix elements in MadEvent with the exported cuts.

Only parameters, crossing and cuts come from the export. MG5_aMC 3.8.1
generates the full loop-induced process and runs its own adaptive survey
in a private work directory. No SPINAS library or cached amplitudes enter.
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess

# These are physical incident and outgoing particles, not all-incoming labels.
NAMES = {'G': 'g', 'A': 'a', 'W+': 'w+', 'W-': 'w-', 'Z': 'z', 'h': 'h',
         'e': 'e-', 'E': 'e+', 'm': 'mu-', 'M': 'mu+', 'l': 'ta-', 'L': 'ta+',
         'ne': 've', 'Ne': 've~', 'nm': 'vm', 'Nm': 'vm~', 'nl': 'vt', 'Nl': 'vt~'}


def run(cmd, path, logname, **opts):
    log = path/logname
    with log.open('w') as stream:
        ret = subprocess.run(cmd, cwd=path, text=True, stdout=stream, stderr=subprocess.STDOUT, **opts)
    if ret.returncode:
        raise RuntimeError(f'{cmd[0]} failed. See {log}')


def parameters(model):
    values = {'aEWM1': 1/model['alpha'], 'aS': model['alpha_s'], 'MH': model['mh'],
              'MZ': model['mz'], 'MW': model['mw'], 'MU_R': model['scale'],
              'epsIR': 1., 'epsUV': 1.}
    for names, mass in zip(('MT ymt', 'MB ymb', 'MC ymc', 'MS yms', 'MU ymup',
                            'MD ymdo', 'Me yme', 'MM ymm', 'MTA ymtau'), model['fermions']):
        if mass <= 0:
            raise ValueError('Need all model-1 charged masses')
        for key in names.split():
            values[key] = mass
    return values


def update_card(text, values):
    for key,value in values.items():
        if not math.isfinite(value) or len(repr(value)) > 20:
            raise ValueError(f'Invalid value in the native card for {key}')
        pattern = r'(?m)^( +\d+ +)\S+( +# '+key+r' *(?:\(Note: .*)?)$'
        text,n = re.subn(pattern, lambda m: m[1]+repr(value)+m[2], text)
        if n != 1:
            raise ValueError(f'Missing parameter {key}')
    if any(float(row.split()[2]) for row in text.splitlines() if row.lstrip().startswith('DECAY ')):
        raise ValueError('All widths must vanish')
    return text


def generate(args, data):
    root = args.output
    mg = root/'MG'
    if 'version = 3.8.1\n' not in (args.madgraph/'VERSION').read_text():
        raise ValueError('This runner supports MadGraph5_aMC 3.8.1')
    if args.madgraph in root.parents or args.ufo in root.parents:
        raise ValueError('Choose a work directory outside the software installations')
    shutil.copytree(args.madgraph, mg, symlinks=True, ignore=shutil.ignore_patterns(
        'tests', '.git', 'loop_qcd_qed_sm', 'installation-check', '__pycache__', '*.pyc'))
    if any(p.is_symlink() for p in (mg/'input', mg/'input/mg5_configuration.txt', mg/'models', mg/'vendor')):
        raise ValueError('Use local MadGraph model, vendor and configuration directories')
    with (mg/'input/mg5_configuration.txt').open('a') as f:
        f.write('\nauto_update = 0\nautomatic_html_opening = False\nnb_core = 1\n')
    # Use CutTools. Minimize compile time of the unused IREGI backend
    # in this private installation, especially for cmatrix_base.f90.
    make = mg/'vendor/IREGI/src/makefile_ML5_lib'
    if make.is_file() and not make.is_symlink() and make.resolve().is_relative_to(mg):
        make.write_text(make.read_text().replace('\nFFLAGS=-O -g ', '\nFFLAGS=-O0 '))
    model = mg/'models/loop_qcd_qed_sm'
    shutil.copytree(args.ufo, model, ignore=shutil.ignore_patterns('*.pkl','*.pyc','__pycache__'))
    card = (model/'restrict_with_b_mass_no_widths.dat').read_text()
    # Distinguish the regulator symbols only while restricting the UFO,
    # so MG does not freeze or merge them. The physical card sets both to 1.
    values = dict(parameters(data['model']), epsUV=1.12, epsIR=1.13)
    (model/'restrict_benchmark.dat').write_text(update_card(card, values))
    n = data['incoming_count']
    names = [NAMES[x] for x in data['legs']]
    initial, final = ' '.join(names[:n]), ' '.join(names[n:])
    order = 'QCD' if 'G' in data['legs'] else 'QED'
    command = f'{initial} > {final} [noborn={order}]'
    print('Generating native MadLoop', command, flush=True)
    (root/'generate.mg5').write_text(f"""set automatic_html_opening False
set auto_update 0
set nb_core 1
set output_dependencies external
set ninja None
set collier None
set gauge Feynman
import model loop_qcd_qed_sm-benchmark
generate {command}
output madevent process
quit
""")
    run(['MG/bin/mg5_aMC','generate.mg5'],root,'generate.log')
    if not (root/'process/bin/madevent').is_file() or '0 Born,' not in (root/'generate.log').read_text():
        raise RuntimeError(f'Failed to generate a loop-induced process. See {root}/generate.log')


def setup(args, data):
    args.output = args.output.resolve()
    args.madgraph = args.madgraph.resolve(strict=True)
    args.ufo = args.ufo.resolve(strict=True)
    args.output.mkdir(parents=True,exist_ok=False)
    home = args.output/'home'
    home.mkdir()
    os.environ.update(HOME=str(home), MAKEFLAGS='-j1', OMP_NUM_THREADS='1',
                      OPENBLAS_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
    data.update(seed=args.seed, points=args.points, iterations=args.iterations)
    (args.output/'inputs.json').write_text(json.dumps(data, indent=2)+'\n')


def configure_model(args, data, ct_mode=4):
    process = args.output/'process'
    card = process/'Cards/param_card.dat'
    values = parameters(data['model'])
    text = card.read_text()
    if not re.search(r'(?m)^ +\d+ +\S+ +# MU_R *$', text):
        del values['MU_R']
    card.write_text(update_card(text, values))
    # Keep the external decimal input in the compiled parameter include.
    reader = process/'bin/internal/check_param_card.py'
    before = reader.read_text()
    if before.count("(variable, ('%e'%float(value))") != 1:
        raise RuntimeError('Unexpected card writer in the generated MadEvent directory')
    reader.write_text(before.replace("(variable, ('%e'%float(value))",
                                     "(variable, ('%.17e'%float(value))"))
    ml = process/'Cards/MadLoopParams.dat'
    text = ml.read_text()
    for key, value in [('MLReductionLib','1'), ('CTModeInit','1'), ('CTModeRun',str(ct_mode)),
                       ('ImprovePSPoint','1'), ('UseLoopFilter','.FALSE.'), ('HelicityFilterLevel','0')]:
        text,n = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+value, text)
        if n != 1:
            raise ValueError(f'Missing MadLoop parameter {key}')
    ml.write_text(text)


def card_alpha_s(alpha_s, scale):
    """Convert the coupling at μ to MadEvent's fixed 91.188 GeV reference.

    Without PDFs, MG 3.8.1 uses two-loop evolution with five flavours above
    4.7 GeV. Invert that running to match the requested coupling at μ.
    """
    if not (scale >= 4.7 and 0 < alpha_s < 1):
        raise ValueError('Need a five-flavour strong coupling and scale above 4.7 GeV')
    b = (11 - 2*5/3)/(4*math.pi)
    c = (102 - 38*5/3)/(16*math.pi**2*b)

    def beta_integral(a):
        return 1/a + c*math.log(c*a/(1+c*a))

    target = beta_integral(alpha_s) - 2*b*math.log(scale/91.188)
    reference = alpha_s
    for _ in range(10):
        residual = beta_integral(reference) - target
        if abs(residual) <= 1e-14:
            return reference
        reference += residual*reference**2*(1+c*reference)
    raise ValueError('Cannot match the MadEvent strong coupling at the requested scale')


def match_card_alpha_s(process, data, settings):
    if 'G' in data['legs']:
        # MadEvent uses the card as alpha_s(91.188), including when the
        # external Z mass is different. Leave its scale evolution intact.
        if ('DATA ZMASS/91.188D0/' not in (process/'Source/alfas_functions.f').read_text() or
                'NLOOP=2' not in (process/'Source/setrun.f').read_text()):
            raise RuntimeError('Unrecognized MadEvent alpha_s evolution')
        card = process/'Cards/param_card.dat'
        model = data['model']
        reference = card_alpha_s(model['alpha_s'], model['scale'])
        card.write_text(update_card(card.read_text(), {'aS': reference}))
        settings['alpha_s_at_91p188_GeV'] = reference


def beam_polarizations(legs):
    """Use only the physical helicity for each model-1 neutrino beam."""
    signs = {'ne': -100, 'nm': -100, 'nl': -100, 'Ne': 100, 'Nm': 100, 'Nl': 100}
    return {f'polbeam{i}': signs[leg] for i, leg in enumerate(legs[:2], 1) if leg in signs}


def fixed_beam_labels(text):
    """Disable both shared and per-beam PDF defaults for fixed incident states."""
    labels = []

    def replace(match):
        labels.append(match[2].lower())
        return '  none' + match[1]

    text = re.sub(r'(?im)^[ \t]*[^#!\s]+([ \t]*=[ \t]*(pdlabel[12]?)\b)', replace, text)
    if sorted(labels) not in (['pdlabel'], ['pdlabel1', 'pdlabel2']):
        raise ValueError('Expected one shared PDF label or two individual beam labels')
    return text


def verify_fixed_beams(compiled, legs):
    """Reject effective beam polarizations even with LPP and PB both zero."""
    for name in ('PDLABEL', 'PDSUBLABEL(1)', 'PDSUBLABEL(2)'):
        values = re.findall(r'(?im)^[ \t]*'+re.escape(name)+r'[ \t]*=[ \t]*(\S+)', compiled)
        if len(values) != 1 or values[0].lower() not in ("'none'", '"none"'):
            raise ValueError(f'Unexpected compiled beam label {name}')
    polarizations = beam_polarizations(legs)
    for i in (1, 2):
        for key, expected in ((f'PB{i}', polarizations.get(f'polbeam{i}', 0)), (f'LPP({i})', 0)):
            values = re.findall(r'(?im)^[ \t]*'+re.escape(key)+r'[ \t]*=[ \t]*(\S+)', compiled)
            if len(values) != 1 or float(values[0].upper().replace('D', 'E')) != expected:
                raise ValueError(f'Unexpected compiled setting {key}')


def add_worker_option(parser):
    parser.add_argument('--native-workers', type=int, default=1, metavar='N',
                        help='Use N CPUs for independent MadEvent channel groups '
                             'for a loop-induced scattering (default 1).')


def survey_card(text, workers):
    """Keep each native grid intact, including its adaptive iterations and counters."""
    if workers < 1:
        raise ValueError('Expected a positive number of native workers')
    if workers == 1:
        return text
    # MG5_aMC 3.8.1 otherwise splits a loop-induced grid within each
    # iteration. Ask MG to parallelize complete channels instead.
    text,n = re.subn(r'(?im)^[ \t]*[^#!\s=]+([ \t]*=[ \t]*survey_splitting\b)',
                     lambda m: '  0'+m[1], text)
    if n>1:
        raise ValueError('Duplicate survey_splitting in run_card.dat')
    return text if n else text.rstrip('\n')+'\n  0 = survey_splitting\n'


def configure_scattering(args, data):
    # By default test both orderings and recover in quadruple precision.
    mode = {'auto': -1, 'double': 1, 'quadruple': 4}[args.precision]
    configure_model(args, data, mode)
    applied = {'CTModeRun': mode}
    process = args.output/'process'
    match_card_alpha_s(process, data, applied)
    card = process/'Cards/run_card.dat'
    # After resolving the two sublabels, MadEvent can read the common
    # label again from the process default. An inherited EVA label changes
    # helicity weights in setrun even for two fixed, unpolarized beams.
    defaults = process/'Cards/run_card_default.dat'
    default_text = fixed_beam_labels(defaults.read_text())
    text = fixed_beam_labels(card.read_text())
    energy, cut = data['energy_GeV'], data['abs_cos_max']
    a,b,c,d = data['masses']
    if not (0 < cut < 1 and math.isfinite(energy) and energy > max(a+b, c+d)):
        raise ValueError('Check the two-body threshold and angular acceptance')
    e1 = (energy**2+(a-b)*(a+b))/(2*energy)
    settings = dict(lpp1=0, lpp2=0, ebeam1=e1, ebeam2=energy-e1, iseed=args.seed,
                    fixed_ren_scale=True, scale=data['model']['scale'], nhel=0, use_syst=False)
    # MG5_aMC normally selects these polarizations automatically. Record
    # them explicitly so a standalone comparison can match its beam sum.
    settings.update(beam_polarizations(data['legs']))
    if 'fixed_fac_scale1' in text:
        settings.update(fixed_fac_scale1=True, fixed_fac_scale2=True)
    else:
        settings.update(fixed_fac_scale=True)
    # Eliminate ordinary object cuts. The same CM-angle acceptance is
    # applied to every two-body channel in MadEvent's user cut hook.
    extra = dict(ptj=0, ptb=0, pta=0, ptl=0, ptgmin=0, etaj=-1, etab=-1, etaa=-1, etal=-1,
                 drjj=0, drll=0, draa=0, drbb=0, draj=0, dral=0, drbj=0, drab=0, drbl=0,
                 drjl=0, mmll=0, mmjj=0, mmll_sf=0, xpta=0, xptj=0, xptl=0, xptb=0)
    for key,value in {**settings,**extra}.items():
        text,n = re.subn(r'(?im)^[ \t]*\S+([ \t]*=[ \t]*'+key+r'\s)', lambda m:'  '+str(value)+m[1], text)
        if n>1 or (key in settings and n!=1):
            raise ValueError(f'Unexpected {key} in run_card.dat')
        if n:
            applied[key] = value
    workers = getattr(args, 'native_workers', 1)
    text = survey_card(text, workers)
    defaults.write_text(default_text)
    card.write_text(text)
    hook = process/'SubProcesses/dummy_fct.f'
    text = hook.read_text()
    if text.count('dummy_cuts=.true.')!=1:
        raise ValueError('Expected one user cut hook in MadEvent')
    bound = f'{cut*cut:.17e}'.replace('e','d')
    hook.write_text(text.replace('dummy_cuts=.true.', f'''dummy_cuts=P(3,3)**2.lt.{bound}
     &    *(P(1,3)**2+P(2,3)**2+P(3,3)**2)'''))
    with (process/'Cards/me5_configuration.txt').open('a') as f:
        f.write('\nautomatic_html_opening = False\nauto_update = 0\n')
        f.write(f'run_mode = {2 if workers > 1 else 0}\nnb_core = {workers}\n')
    data.update(run_card=applied)
    (args.output/'inputs.json').write_text(json.dumps(data, indent=2)+'\n')


def verify_model_inputs(process, data):
    """Check what MadEvent actually compiled for both precision paths."""
    values = parameters(data['model'])
    values['aS'] = data['run_card'].get('alpha_s_at_91p188_GeV', values['aS'])
    compiled = (process/'Source/param_card.inc').read_text()
    for label, value in values.items():
        key = label.upper() if label in ('MU_R', 'aS', 'aEWM1') else 'MDL_'+label.upper()
        for prefix in ('', 'MP__'):
            name = prefix + key
            match = re.search(r'(?m)^\s*'+name+r'\s*=\s*(\S+)', compiled)
            if not match or not math.isclose(float(match[1].split('_')[0].replace('D','e')),
                                             value, rel_tol=2e-14):
                raise ValueError(f'Unexpected compiled input {name}')
    compiled = (process/'Source/run_card.inc').read_text()
    if not re.search(r'(?m)^\s*FIXED_REN_SCALE\s*=\s*\.TRUE\.', compiled):
        raise ValueError('MadEvent did not use a fixed renormalization scale')
    settings = {'SCALE': data['model']['scale']}
    if data['incoming_count'] == 2:
        verify_fixed_beams(compiled, data['legs'])
        for i in (1, 2):
            settings[f'EBEAM({i})'] = data['run_card'][f'ebeam{i}']
    for name, value in settings.items():
        match = re.search(r'(?m)^\s*'+re.escape(name)+r'\s*=\s*(\S+)', compiled)
        if not match or not math.isclose(float(match[1].replace('D','e')), value, rel_tol=2e-14):
            raise ValueError(f'Unexpected compiled setting {name}')


def verify_channel_set(process):
    """Match the complete grid set selected by MadEvent's own symmetry table."""
    root = process/'SubProcesses'
    expected = set()
    for name in (root/'subproc.mg').read_text().split():
        for row in (root/name/'symfact.dat').read_text().splitlines():
            tag, factor = row.split()
            if int(factor) > 0:
                channel = Path(name)/('G'+tag)
                if channel in expected:
                    raise RuntimeError(f'Repeated native channel {channel}')
                expected.add(channel)
    actual = {p.parent.relative_to(root) for p in root.glob('P*/G*/results.dat')}
    if not expected or expected != actual:
        raise RuntimeError(f'Incomplete or split native survey. Missing {sorted(expected-actual)}, '
                           f'unexpected {sorted(actual-expected)}')


def survey_diagnostics(output):
    """Retain MadLoop's stability counters separately from the MC error."""
    grids = sorted((output/'process/SubProcesses').glob('P*/G*/results.dat'))
    if not grids:
        raise RuntimeError('Missing native MadEvent survey grids')
    flagged = 0
    with (output/'madloop_status.tsv').open('w') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['grid', 'samples', 'iterations', 'madloop_calls', 'stability_unknown',
                         'stable', 'rescued', 'exceptional', 'cuttools_quadruple'])
        for path in grids:
            result = path.read_text()
            row = result.partition('\n')[0].split()
            if len(row) < 6 or not row[5].isdigit() or int(row[5]) < 3:
                # MadEvent can still quote a total when a single mapping
                # has no accepted points. That is not evidence of a zero.
                for log in sorted(path.parent.glob('run*_app.log')):
                    with log.open(errors='replace') as fp:
                        lost = any(line.strip().startswith('No points passed cuts!') for line in fp)
                    if lost:
                        raise RuntimeError(f'Incomplete native integration in {path.parent}. '
                                           'MadEvent reported "No points passed cuts!" '
                                           'Check the physical cuts and repeat with more --points '
                                           f'at the same cuts. See {log}.')
                raise RuntimeError(f'Incomplete native integration in {path}')
            # The unit digit identifies the reduction library. The hundreds
            # digit reports stability. These count helicity calls, not points.
            def counts(tag):
                values = re.search(r'<'+tag+'>(.*?)</'+tag+'>', result, re.S)
                if not values:
                    raise RuntimeError(f'Missing MadLoop {tag} in {path}')
                return [int(x) for x in values[1].split(',')]

            status = counts('h_return_code')
            writer.writerow([str(path.parent.relative_to(output/'process/SubProcesses')),
                             row[3], row[5], counts('n_evals')[0], *status[1:5],
                             counts('u_return_code')[9]])
            # In generated loop_matrix.f, H=3 means that a stability
            # rescue succeeded. Only H=4 signals an unsuccessful rescue.
            flagged += status[4]
    if flagged:
        raise RuntimeError(f'MadLoop reported {flagged} exceptional calls after failed rescue. '
                           f'Check {output}/madloop_status.tsv before comparing rates.')


def survey(args, data):
    process = args.output/'process'
    print('Running the native MadEvent survey', flush=True)
    (process/'survey.in').write_text(
        f'survey matched --points={args.points} --iterations={args.iterations} --accuracy=0.001\nquit\n')
    run(['./bin/madevent', 'survey.in'], process, 'survey.log')
    verify_model_inputs(process, data)
    log = (process/'survey.log').read_text()
    if f'Using random number seed offset = {args.seed}\n' not in log:
        raise RuntimeError('Native MadEvent used an unexpected survey seed')
    random_state = (process/'SubProcesses/randinit').read_text()
    data['run_card']['survey_randinit'] = int(random_state.split('=')[1])
    (args.output/'inputs.json').write_text(json.dumps(data, indent=2)+'\n')
    if 'INFO: End survey' not in log or (process/'error').exists():
        raise RuntimeError(f'Native survey did not finish. See {process}/survey.log')
    path = process/'SubProcesses/results.dat'
    if not path.is_file():
        raise RuntimeError(f'Native survey produced no results. See {process}/survey.log')
    if getattr(args, 'native_workers', 1) > 1:
        verify_channel_set(process)
    survey_diagnostics(args.output)
    row = path.read_text().splitlines()[0].split()
    value = float(row[9])
    error = math.hypot(float(row[1]), float(row[2]))
    calls = int(row[3])
    if not (math.isfinite(value) and math.isfinite(error) and value>0 and error>=0 and calls>0
            and math.isclose(value,float(row[0]),rel_tol=1e-4)):
        raise RuntimeError('Native survey returned an invalid cross section')
    legs = data['legs']
    label = ' '.join(legs[:2])+' -> '+' '.join(legs[2:])
    with (args.output/'rates.tsv').open('w') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['process','host','value_pb','error_pb','calls'])
        writer.writerow([label,'MG5_aMC',value,error,calls])
    print(f'Native MG5_aMC   {label}   {value:.9g} +/- {error:.4g} pb   {calls} calls',flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', type=Path, help='HEPCAT integration.json or inputs.json')
    parser.add_argument('--madgraph', type=Path, required=True)
    parser.add_argument('--ufo', type=Path, required=True, help='Extracted loop_qcd_qed_sm directory')
    parser.add_argument('--output', type=Path, required=True, help='New work directory')
    parser.add_argument('--precision', choices=['auto', 'double', 'quadruple'], default='auto',
                        help='MadLoop stability test and rescue (auto) or a single precision mode')
    parser.add_argument('--points', type=int, default=1000, help='Starting points per survey channel')
    parser.add_argument('--iterations', type=int, default=4)
    parser.add_argument('--seed', type=int, default=8411)
    add_worker_option(parser)
    args = parser.parse_args()
    if args.native_workers < 1:
        parser.error('--native-workers must be positive')
    if args.precision != 'auto':
        print('A fixed precision was selected. MadLoop will not compare reduction orderings.',
              flush=True)
    data = json.loads(args.inputs.read_text())
    if len(data.get('model', {}).get('fermions', [])) != 9:
        parser.error('Need the nine model-1 charged masses')
    if (data.get('status')!='available' or data.get('weight')!='loop squared'
            or len(data['legs'])!=4 or len(data['masses'])!=4
            or data['incoming_count']!=2 or data['widths'] or data['pdf']):
        parser.error('Use a finite no-Born scattering, zero widths and fixed parton beams')
    if not (args.points >= 10 and args.iterations>=3 and 1<=args.seed<=30080):
        parser.error('Use >=10 points, >=3 iterations and seed 1 to 30080')
    setup(args, data)
    generate(args, data)
    configure_scattering(args, data)
    survey(args, data)


if __name__ == '__main__':
    main()
