"""Compare SPINAS host integrals with a separate native MadGraph5_aMC run."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

import nlo_reference
import native_mg
from sm_measurement import check_veto_reference, physical, same_inputs


def native_driver(data):
    """Only use the no-Born driver when the first rate is the loop square."""
    check_veto_reference(data)
    if (data.get('status') == 'available' and data.get('weight') == 'loop squared'
            and data['widths'] == 0 and data['pdf'] is False):
        if data['incoming_count'] == 2:
            return 'native_mg.py'
        if data['legs'] in (['h','A','A'], ['h','Z','A'], ['h','G','G']):
            return 'native_decay.py'
    if (data.get('status') == 'available' and data.get('radiation') in ('massive subtraction','gluon jets')
            and data['incoming_count'] == 2 and data['widths'] == 0 and data['pdf'] is False
            and data.get('sampling') == 'signed smooth'):
        return 'nlo_reference.py'
    raise ValueError('No automatic native MG comparison for this observable. '
                     'A loop square cannot replace a Born interference or an inclusive NLO rate.')


def rates(directory, process, unit, expected, signed=False):
    results = {}
    with (directory / 'rates.tsv').open() as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            host = row['host']
            if row['process'] != process or host not in expected or host in results:
                raise ValueError(f'Unexpected or duplicate rate in {directory}')
            value, error = float(row['value_'+unit]), float(row['error_'+unit])
            calls = int(row['calls'])
            if not (calls > 0 and math.isfinite(value) and (signed or value > 0)
                    and math.isfinite(error) and error >= 0):
                raise ValueError(f'Invalid {host} survey in {directory}')
            results[host] = (value, error, calls)
    if results.keys() != set(expected):
        raise ValueError(f'Missing integration results in {directory}')
    return results


def compare(hosts, native, expected=('n_calchep','MadEvent')):
    data = json.loads((hosts / 'inputs.json').read_text())
    nlo = native_driver(data) == 'nlo_reference.py'
    other = json.loads((native / 'inputs.json').read_text())
    # Keep physics, normalizations and cuts identical. The surveys may
    # have different statistical settings and different random streams.
    same_inputs(physical(data),physical(other))
    i = data['incoming_count']
    unit = 'GeV' if i == 1 else 'pb'
    label = ' '.join(data['legs'][:i])+' -> '+' '.join(data['legs'][i:])
    tested = rates(hosts, label, unit, expected, signed=nlo)
    if nlo:
        ref, err, count = nlo_reference.result(native)
    else:
        ref, err, count = rates(native, label, unit, ('MG5_aMC',))['MG5_aMC']
        with (native / 'madloop_status.tsv').open() as f:
            grids = list(csv.DictReader(f, delimiter='\t'))
            if not grids:
                raise ValueError('Missing native stability records')
            for grid in grids:
                n = int(grid['madloop_calls'])
                counts = [int(grid[k]) for k in ('stable','rescued','stability_unknown')]
                if int(grid['exceptional']) or min(counts) < 0 or n <= 0 or sum(counts) != n:
                    raise ValueError('Incomplete MadLoop evaluation or unsuccessful rescue')
    report = native / 'comparison.tsv'
    with report.open('w') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['process','host','unit','spinas','error','calls','native_mg',
                         'native_error','native_calls','difference','relative_difference',
                         'combined_mc_error','pull'])
        source = 'MadGraph + MadLoop' if nlo else 'MG5_aMC'
        counts = 'angles' if nlo else 'calls'
        print(f'{source}  {ref:.10g} +/- {err:.4g} {unit} ({count} {counts})')
        for name,(value,error,calls) in tested.items():
            diff = value-ref
            sigma = math.hypot(error,err)
            # The isotropic two-body decay can have negligible MC error.
            # Roundoff in program constants is not a sampling fluctuation.
            independent = nlo or not (name == 'MadEvent' and data.get('seed') == other.get('seed'))
            meaningful = i == 2 and independent and sigma > 0
            pull = diff/sigma if meaningful else None
            writer.writerow([label,name,unit,value,error,calls,ref,err,count,diff,diff/ref if ref else '',
                             sigma if meaningful else '',pull])
            print(f'{name:12} {value:.10g} +/- {error:.4g} {unit}   ' +
                  (f'relative difference {diff/ref:+.5g}' if ref else f'difference {diff:+.5g}') + (f' ({pull:+.2f} sigma)' if meaningful else ''))
    print(f'Comparison saved in {report}')


def native_survey(args, data):
    """Run the independent generator and survey without reading the host rates."""
    driver = Path(__file__).resolve().with_name(native_driver(data))
    native = args.output / 'native'
    seed = (data.get('seed', 8411) + 15039) % 30080 + 1
    workers = getattr(args, 'native_workers', 1)
    if workers < 1 or (workers != 1 and driver.name != 'native_mg.py'):
        raise ValueError('--native-workers requires a positive count and a loop-induced scattering')
    if driver.name == 'nlo_reference.py':
        nlo_reference.run(args, data, native, seed)
        return native
    cmd = [sys.executable, '-B', str(driver), str(args.output / 'inputs.json'),
           '--madgraph', str(args.madgraph), '--ufo', str(args.native_ufo),
           '--output', str(native), '--seed', str(seed)]
    if workers > 1:
        cmd.extend(['--native-workers', str(workers)])
    if data['incoming_count'] == 2:
        cmd.extend(['--points', str(args.points), '--iterations', str(args.iterations),
                    '--precision', getattr(args,'precision','auto')])
    else:
        # The unpolarized two-body width is isotropic.
        cmd.extend(['--points', '10', '--iterations', '3'])
    subprocess.run(cmd, check=True)
    return native


def run_native(args, data, expected):
    native = native_survey(args, data)
    compare(args.output, native, expected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='Completed SPINAS integration with both hosts')
    parser.add_argument('--reference', type=Path, help='Use an existing, independently integrated native report')
    parser.add_argument('--native-ufo', type=Path, help='Extracted loop_qcd_qed_sm directory')
    parser.add_argument('--madgraph', type=Path)
    parser.add_argument('--points', type=int, default=200)
    parser.add_argument('--iterations', type=int, default=4)
    parser.add_argument('--precision', choices=['auto','double','quadruple'], default='auto')
    native_mg.add_worker_option(parser)
    nlo_reference.add_options(parser)
    args = parser.parse_args()
    if args.reference:
        if args.madgraph or args.native_ufo or args.native_workers != 1:
            parser.error('Use --reference alone to compare an existing native run')
        compare(args.output, args.reference)
        return
    if not (args.native_ufo and args.madgraph):
        parser.error('A new reference requires --madgraph and --native-ufo')
    data = json.loads((args.output/'inputs.json').read_text())
    driver = native_driver(data)
    if args.native_workers < 1 or (args.native_workers != 1 and driver != 'native_mg.py'):
        parser.error('--native-workers requires a positive count and a loop-induced scattering')
    if data['incoming_count'] == 1 and args.precision != 'auto':
        parser.error('Decay validation uses the higher precision by default')
    expected = ['n_calchep','MadEvent']
    i = data['incoming_count']
    label = ' '.join(data['legs'][:i])+' -> '+' '.join(data['legs'][i:])
    rates(args.output, label, 'GeV' if i == 1 else 'pb', expected, signed=native_driver(data)=='nlo_reference.py')
    run_native(args, data, expected)


if __name__ == '__main__':
    main()
