#!/usr/bin/env python3
"""Report finite 2 -> 2 follow-ups separately from each original failed survey."""

import argparse
import csv
import json
import math
from pathlib import Path

from audit import (ENERGY, check_constant_rate, calchep_common_pb, check_inputs, compare, pull, require,
                   resolved_native_rate, rows, verify_grid)
from native_mg import beam_polarizations


def stability(folder):
    grids = rows(folder/'madloop_status.tsv')
    require(grids and len({r['grid'] for r in grids}) == len(grids),
            'Missing or repeated native grids')
    fields = ['samples','iterations','madloop_calls','stability_unknown','stable',
              'rescued','exceptional','cuttools_quadruple']
    totals = dict.fromkeys(fields, 0)
    for record in grids:
        r = {k:int(record[k]) for k in fields}
        require(min(r.values()) >= 0 and r['samples'] > 0 and r['iterations'] >= 3 and
                r['madloop_calls'] > 0 and r['exceptional'] == 0 and
                r['madloop_calls'] == r['stable'] + r['rescued'] + r['stability_unknown'],
                'Native grid failed the status check')
        for key in fields:
            totals[key] += r[key]
    return totals


def reference_rate(out, native, full, host):
    legs = host['legs']
    if full:
        data = json.loads((native/'inputs.json').read_text())
        report, = rows(full/'supplemental.tsv')
        require(report['host'] == 'MG5_aMC_full_weight' and report['legs'].split(',') == legs and
                int(report['seed']) == data['seed'] and int(report['config']) > 0 and
                min(int(report[k]) for k in ('amplitudes','flows','spins','divisor')) > 0,
                'Wrong or incomplete full-weight record')
        for key in ('config','randinit','amplitudes','flows','spins','divisor'):
            out[key] = int(report[key])
        out['method'] = report['host']
        out['pole_warnings_printed'] = len(rows(full/'pole-warnings.tsv'))
        rate = float(report['value_pb']),float(report['error_pb']),int(report['calls'])
        require(all(math.isfinite(x) and x > 0 for x in rate), 'Invalid full-weight rate')
    else:
        data = check_inputs(native, legs)
        out['method'] = 'MG5_aMC_stock'
        out['randinit'] = data['run_card']['survey_randinit']
        rate = compare.rates(native, out['process'], 'pb', ('MG5_aMC',))['MG5_aMC']
    compare.same_inputs(compare.physical(host), compare.physical(data))
    card = data['run_card']
    require(1 <= data['seed'] <= 30080 and host['seed'] != data['seed'] == card['iseed'] and
            all(card.get(k) == v for k,v in beam_polarizations(legs).items()),
            'Native seed or beam mismatch')
    out.update(seed=data['seed'], reduction=card['CTModeRun'], native_dir=native,
               full_weight_dir=full or '', **stability(full or native))
    if full:
        require(rate[2] == out['samples'], 'Call count mismatch')
    return rate


def grid_tests(out, source, measured, data):
    verify_grid(measured)
    reference = rows(source)
    verify_grid(reference)
    legs = data['legs']
    flags = []
    for r in reference+measured:
        require(float(r['square']) > 0, 'Nonpositive point')
        if 'process' in r:
            require(r['process'] in (' '.join(legs), ''.join(legs)), 'Different process at a point')
    if beam_polarizations(legs):
        require(all(x in ('h','Z','A','ne','Ne','nm','Nm','nl','Nl') for x in legs),
                'Unsupported polarized beam')
        count = math.prod({'h':1,'Z':3}.get(x,2) for x in legs)
        factor = 2**len(beam_polarizations(legs))
        for r in reference:
            require(int(r['physical_configs'])*factor == count and
                    math.isclose(float(r['square']), factor*float(r['unpolarized']), rel_tol=1e-7),
                    'Unmatched physical beam spin sum')
        out['active_configs'] = count//factor
    if 'status' in reference[0]:
        require(all(int(r['status'])//100%10 != 4 for r in reference), 'Unstable point')
        for term in ('single','double'):
            vals = [abs(float(r[term])) for r in reference]
            require(all(map(math.isfinite, vals)), 'Nonfinite pole')
            out['max_'+term] = max(vals)
            if max(vals) > 1.e-7*max(float(r['square']) for r in reference):
                flags.append(term.upper()+'_POLE_REVIEW')
    out['max_point_relative'] = max(abs(float(h['square'])/float(m['square'])-1)
                                    for h,m in zip(measured, reference))
    if out['max_point_relative'] > 1.e-7:
        flags.append('POINT_REVIEW')
    def scale(x,y):
        return math.sqrt((ENERGY**2-(x+y)**2)*(ENERGY**2-(x-y)**2))
    a,b,c,d = data['masses']
    flux = 389379338.*scale(c,d)/(32*math.pi*ENERGY**2*scale(a,b))
    for n in ('8','16'):
        out['madloop_'+n+'_pb'] = flux*math.fsum(float(r['square'])*float(r['weight'])
                                                 for r in reference if r['order'] == n)
    return flags


def summary(host, grid, native, full):
    legs = json.loads((host/'inputs.json').read_text())['legs']
    data = check_inputs(host, legs)
    require(data['weight'] == 'loop squared', 'A finite loop-induced channel is required')
    name = ' '.join(legs[:2])+' -> '+' '.join(legs[2:])
    out = dict(process=name, status='', host_dir=host, reference_grid=grid, host_seed=data['seed'])
    rates = compare.rates(host,name,'pb',('n_calchep','MadEvent'))
    rates['native'] = reference_rate(out,native,full,data)
    measured = rows(host/('host.tsv' if (host/'host.tsv').exists() else 'finite.tsv'))
    flags = grid_tests(out,grid,measured,data)
    fine = out['madloop_16_pb']
    if any(0 < r[1] < abs(fine-out['madloop_8_pb']) for r in rates.values()):
        flags.append('GRID_REVIEW')
    for source,rate in rates.items():
        prefix = {'n_calchep':'ch','MadEvent':'me','native':'native'}[source]
        require(source != 'native' or rate[1] > 0, 'Invalid native survey uncertainty')
        out[prefix+'_pb'],out[prefix+'_error_pb'],out[prefix+'_calls'] = rate
        if source == 'n_calchep':
            rate = calchep_common_pb(rate)
        if rate[1]:
            out[prefix+'_pull'] = pull(rate,(fine,0.))
        else:
            check_constant_rate(out,rate,measured,rows(grid),data['masses'])
        if source != 'native':
            out[prefix+'_native_pull'] = pull(rate,rates['native'])
    if (not resolved_native_rate(rates['native'],fine) or
            max(abs(v) for k,v in out.items() if k.endswith('_pull')) > 4):
        flags.append('RATE_REVIEW')
    out['status'] = ','.join(flags) if flags else 'SUPPLEMENT_AGREES'
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--host',type=Path,required=True)
    p.add_argument('--grid',type=Path,required=True,help='Direct MadLoop angular table')
    p.add_argument('--native',type=Path,required=True,help='Follow-up inputs.json directory')
    p.add_argument('--full',type=Path,help='Separate inspected full-weight report, only for lost maps')
    p.add_argument('--output',type=Path,required=True)
    args = p.parse_args()
    out = summary(args.host,args.grid,args.native,args.full)
    with args.output.open('w') as f:
        writer = csv.DictWriter(f,fieldnames=list(out),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerow(out)
    print(out['process'],out['status'],out['method'],args.output)
    if out['status'] != 'SUPPLEMENT_AGREES':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
