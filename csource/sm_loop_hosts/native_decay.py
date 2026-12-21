#!/usr/bin/env python3
"""Independent MadLoop and MadEvent radiative Higgs widths at model-1 inputs.

Supply integration.json from hepcat-loop and the MG5_aMC 3.8.1 and
loop_qcd_qed_sm source directories. Only the input parameters and cuts are
read from HEPCAT. MadGraph supplies both the matrix element and phase space.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import re

from native_mg import (configure_model, generate, match_card_alpha_s, run,
                       setup, survey_diagnostics, verify_model_inputs)


def configure_decay(args, data):
    process = args.output / 'process'
    virtual, = (process / 'SubProcesses').glob('PV*')
    channel = data['channel']
    process_name = 'h > ' + ' '.join(channel)
    identical = channel != 'za'
    strong = channel == 'gg'
    order = 'QCD' if strong else 'QED'
    loops, rational, uv = (12, 6, 0) if strong else (44, 10, 0 if identical else 2)
    counts = f'0 Born, {loops} loops, {rational} R2, {uv} UV'
    matrix = (virtual / 'loop_matrix.f').read_text()
    if (counts not in (args.output / 'generate.log').read_text()
            or f'Process: {process_name} [ noborn = {order} ]' not in matrix
            or not re.search(r'DATA IDEN/\s*' + ('2' if identical else '1') + '/', matrix)):
        raise ValueError(f'Unexpected {process_name} content or symmetry factor')
    coefficients = ''.join(p.read_text() for p in virtual.glob('coef_construction_*.f'))
    masses = 'MT MB MC MS MU MD'.split()
    if not strong:
        masses.extend(['ME', 'MM', 'MTA', 'MW'])
    for mass in masses:
        if not re.search(r'\bMDL_' + mass + r'\b', coefficients):
            raise ValueError('Missing charged loop species ' + mass)

    configure_model(args, data)
    # The scalar is at rest. Integrate over its full two-body phase space,
    # summing all helicities rather than sampling the forbidden spin pairs.
    settings = dict(nhel=0, iseed=args.seed, fixed_ren_scale=True,
                    scale=data['model']['scale'], use_syst=False)
    if strong:
        settings.update(ptj=0, ptjmax=-1, etaj=-1,
                        drjj=0, drjjmax=-1, mmjj=0, mmjjmax=-1, xptj=0)
    else:
        settings.update(pta=0, ptamax=-1, etaa=-1, etaamin=0)
        if identical:
            settings.update(draa=0, draamax=-1, mmaa=0, mmaamax=-1, xpta=0)
    card = process / 'Cards/run_card.dat'
    text = card.read_text()
    for key, value in settings.items():
        text, n = re.subn(r'(?im)^[ \t]*\S+([ \t]*=[ \t]*' + key + r'\s)',
                          lambda m: '  ' + str(value) + m[1], text)
        if n != 1:
            raise ValueError('Unexpected run-card entry ' + key)
    card.write_text(text)
    match_card_alpha_s(process, data, settings)
    with (process / 'Cards/me5_configuration.txt').open('a') as config:
        config.write('\nrun_mode = 0\nnb_core = 1\nautomatic_html_opening = False\nauto_update = 0\n')
    # Increase the printed precision of the signed integral in results.dat.
    # No matrix element, sampling or integration arithmetic is changed.
    sample = process / 'Source/dsample.f'
    text = sample.read_text()
    if '3e13.5' not in text:
        raise ValueError('Unexpected MadEvent survey report format')
    sample.write_text(text.replace('3e13.5', '3e23.15'))
    data['run_card'] = settings
    (args.output / 'inputs.json').write_text(json.dumps(data, indent=2) + '\n')


def integrate(args, data):
    process = args.output / 'process'
    # Use the same native survey as calculate_decay_widths, allowing the
    # caller to change its point budget. No inverse production cross section.
    (process / 'survey.in').write_text(
        f'survey width --points={args.points} --iterations={args.iterations} --accuracy=0.0001\nquit\n')
    print('Running the native MadEvent decay survey', flush=True)
    run(['./bin/madevent', 'survey.in'], process, 'survey.log')
    verify_model_inputs(process, data)
    channel = process / ('SubProcesses/P0_h_' + data['channel'])
    if (channel / 'symfact.dat').read_text().split() != ['1', '1']:
        raise RuntimeError('Expected one native integration channel')
    grid = channel / 'G1'
    result = grid / 'results.dat'
    log = (process / 'survey.log').read_text()
    if (not result.is_file() or 'End survey' not in log
            or not re.search(r'Width\s*:[^\n]*GeV', log)):
        raise RuntimeError(f'No completed decay survey. See {process}/survey.log')
    external = (channel / 'nexternal.inc').read_text()
    survey = (grid / 'input_app.txt').read_text()
    if (not re.search(r'NINCOMING\s*=\s*1\b', external)
            or not re.search(r'NEXTERNAL\s*=\s*3\b', external)
            or not re.search(r'(?m)^\s*0\s*!Helicity Sum/event', survey)):
        raise RuntimeError('Expected native 1 -> 2 phase space with exact helicity summation')
    survey_diagnostics(args.output)
    row = result.read_text().splitlines()[0].split()
    value, error = float(row[9]), math.hypot(float(row[1]), float(row[2]))
    calls, iterations = int(row[3]), int(row[5])
    if not (math.isfinite(value) and value > 0 and math.isfinite(error)
            and calls > 0 and iterations >= 3):
        raise RuntimeError('Invalid or incomplete MadEvent integral')
    # Compare the signed channel integral with the independently formatted
    # summary. MadEvent rounds the latter to five significant figures.
    summary = (process / 'SubProcesses/results.dat').read_text().splitlines()[0].split()
    if not math.isclose(value, float(summary[0]), rel_tol=6e-5):
        raise RuntimeError('Inconsistent native channel and total decay widths')
    label = 'h -> ' + ' '.join(data['legs'][1:])
    with (args.output / 'rates.tsv').open('w') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['process', 'host', 'value_GeV', 'error_GeV', 'calls'])
        writer.writerow([label, 'MG5_aMC', value, error, calls])
    print(f'Native MG5_aMC {label}   {value:.12g} +/- {error:.4g} GeV '
          f'({calls} calls in {iterations} iterations)')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', type=Path, help='HEPCAT integration.json or inputs.json')
    parser.add_argument('--madgraph', type=Path, required=True)
    parser.add_argument('--ufo', type=Path, required=True, help='Extracted loop_qcd_qed_sm directory')
    parser.add_argument('--output', type=Path, required=True, help='New work directory')
    parser.add_argument('--points', type=int, default=100, help='Starting survey points')
    parser.add_argument('--iterations', type=int, default=3, help='Maximum survey iterations')
    parser.add_argument('--seed', type=int, default=8411)
    args = parser.parse_args()
    data = json.loads(args.inputs.read_text())
    modes = {'aa': (['h', 'A', 'A'], 0), 'gg': (['h', 'G', 'G'], 0),
             'za': (['h', 'Z', 'A'], data.get('model', {}).get('mz'))}
    legs, mass = modes.get(data.get('channel'), (None, None))
    if (not legs or data.get('status') != 'available' or data.get('weight') != 'loop squared'
            or data.get('legs') != legs or data['incoming_count'] != 1
            or data['masses'] != [data['model']['mh'], mass, 0] or data['widths'] or data['pdf']
            or data['abs_cos_max'] != 1 or len(data['model']['fermions']) != 9):
        parser.error('Use an inclusive h -> A A, Z A or G G export with zero widths and all charged masses')
    if not (args.points >= 10 and args.iterations >= 3 and 1 <= args.seed <= 30080):
        parser.error('Use >=10 points, >=3 iterations and seed 1 to 30080')
    setup(args, data)
    generate(args, data)
    configure_decay(args, data)
    integrate(args, data)


if __name__ == '__main__':
    main()
