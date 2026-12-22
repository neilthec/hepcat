#!/usr/bin/env python3
"""Compare exported HEPCAT surveys with independent MadGraph and MadLoop runs.

From the repository root run
python3 tests/SM-1-loop-inventory/radiation-report.py tests/results/sm-ir \
    --output tests/results/sm-ir/validation.tsv --require-complete

Use the highest numeric job ID for each family on each side. A new,
incomplete rerun remains visible even if an older result passed. The
group summary and the individual real-emission probes are written next
to the main table. A large pull flags a comparison for follow-up.
"""
import argparse
from collections import Counter
import csv
import json
from math import fsum, hypot, isclose, isfinite, log, pi, sqrt
from pathlib import Path
import sys
import random
import runpy

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'csource/sm_loop_hosts'))
from sm_measurement import (check_jet_resolution, check_transfers, check_veto_reference, physical,
                            radiation_probes, same_inputs)

HOSTS = ('n_calchep', 'MadEvent')
COLUMNS = ['index', 'group', 'incoming_family', 'process', 'host_job', 'reference_job',
           'status', 'notes', 'mg_pb', 'mg_error_pb', 'angles', 'real_per_angle']
for name in HOSTS:
    COLUMNS.extend(name+'_'+suffix for suffix in ('pb', 'error_pb', 'calls', 'pull'))
COLUMNS += ['virtual_checks','max_virtual_over_born','real_checks', 'max_real_relative', 'max_pole_over_born', 'max_abs_pull']
PROBES = 'index group process z boson fraction spinas madgraph relative_difference'.split()
SUMMARY = ('group families pass missing invalid failed review virtual_checks max_virtual_over_born real_checks '
           'max_real_relative max_pole_over_born max_abs_pull').split()


def read_table(path, sep='\t'):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream, delimiter=sep))


def write_table(path, columns, rows):
    with path.open('w', newline='') as stream:
        out = csv.DictWriter(stream, columns, delimiter='\t', lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(row, key):
    x = float(row[key])
    require(isfinite(x), 'nonfinite '+key)
    return x


def inventory(base):
    with (base/'families.tsv').open() as stream:
        rows = [(int(i), group, legs) for i, group, legs in csv.reader(stream, delimiter='\t')]
    require(sorted(i for i, _, _ in rows) == list(range(197))
            and len({x for _, _, x in rows}) == len(rows), 'invalid or incomplete inventory')
    return sorted(rows)


def latest(base):
    result = {}
    for job in sorted((p for p in base.glob('*') if p.name.isdigit() and p.is_dir()),
                      key=lambda p: int(p.name)):
        for family in job.iterdir():
            if family.is_dir() and family.name.isdigit():
                result[int(family.name)] = family
    return result


def process(data, family):
    require(data['status'] == 'available' and data['incoming_count'] == 2 and
            not data['widths'] and data['pdf'] is False, 'invalid scattering settings')
    a, b, c, d = data['legs']
    def cross(p):
        if p in ('A', 'G', 'Z', 'h'):
            return p
        return {'W+':'W-', 'W-':'W+'}.get(p, p[0].swapcase()+p[1:])
    require(sorted([a, b, cross(c), cross(d)]) == sorted(family.split()), 'family crossing mismatch')
    return f'{a} {b} -> {c} {d}'


def coefficients(row, total):
    b, v, p, s, ip, r, weight = (number(row, k) for k in
                                ('born', 'virtual', 'pole', 'soft', 'integrated_pole', 'remainder', total))
    require(b > 0 and abs(fsum([b, v, s, r, -weight])) <=
            1.e-11 * max(b, abs(v), abs(s), abs(r)), 'inconsistent integrand components')
    return abs(p + ip) / b


def integration(path, data, out):
    rows = read_table(path/'integrand.csv', ',')
    count = out['angles']
    require(count >= 2 and count % 2 == 0 and len(rows) == count, 'incomplete angular sample')
    q, cut = data['energy_GeV'], data['abs_cos_max']
    def momentum(a, b):
        require(q > a+b, 'closed reference channel')
        return sqrt((q-a-b)*(q+a+b)*(q+b-a)*(q+a-b))/(2*q)
    phase = 389379338.*cut/(16*pi*q*q)*momentum(*data['masses'][2:])/momentum(*data['masses'][:2])
    if data['legs'][2] == data['legs'][3]:
        phase /= 2
    values, angles = [], set()
    pole = 0.
    for i, row in enumerate(rows):
        z = number(row, 'cosine')
        require(z not in angles and i//2 <= count*(1+z/cut)/4 < i//2+1, 'wrong angular stratum')
        angles.add(z)
        pole = max(pole, coefficients(row, 'weight'))
        values.append(phase * number(row, 'weight'))
    mean = fsum(values)/count
    err = sqrt(fsum((x-y)**2 for x,y in zip(values[::2],values[1::2])))/count
    for item, value in [('mg_pb', mean), ('mg_error_pb', err)]:
        require(isclose(out[item], value, rel_tol=1e-9, abs_tol=1e-13*max(map(abs,values))),
                'integrand disagrees with '+item)
    return pole


def virtual_grid(ref, out):
    # Recompute differences from the actual numbers. The MC comparison
    # alone can conceal a sign or normalization error near one angle.
    values = {number(row,'cosine'):row for row in read_table(ref/'integrand.csv', ',')}
    required = {(name,z) for z in values
                for name in ('born','virtual','pole','soft','integrated_pole')}
    peak = 0.
    for row in read_table(ref/'points.tsv'):
        term, z = row['term'], number(row,'cosine')
        if term in ('real A','real G'):
            continue  # Checked separately against the host probes.
        require((term,z) in required, 'unexpected or duplicate virtual point')
        required.remove((term,z))
        expected = number(values[z],term)
        require(expected == number(row,'reference'), 'virtual point from another sample')
        delta = abs(number(row,'spinas')-expected)/number(values[z],'born')
        require(isclose(delta, number(row,'normalized_error'), rel_tol=1e-12, abs_tol=1e-18),
                'incorrect normalized difference')
        peak = max(peak, delta)
    require(not required, 'incomplete virtual comparisons')
    out.update(virtual_checks=len(values), max_virtual_over_born=peak)


def radiation(host, ref, data, out):
    # Fractions are 2 E / sqrt(s). Different pole regulators or exclusive
    # cuts must never be compared as though they were the same observable.
    angles, fractions = radiation_probes(data)
    expected = {(z, b, f) for z in angles
                for b in ('AG' if data['real_gluon'] else 'A') for f in fractions}
    def samples(path):
        result = {}
        for row in read_table(path):
            key = (number(row,'z'),row['boson'],number(row,'fraction'))
            require(key not in result, 'duplicate real point in '+path.name)
            result[key] = row
        require(set(result) == expected, 'unexpected set of real points in '+path.name)
        return result
    actual = samples(host/'points.tsv')
    control = samples(ref/'real.tsv')
    probes = []
    for key in sorted(expected):
        z, boson, f = key
        a, b = actual[key], control[key]
        x, y = number(a,'real'), number(b,'real')
        require(min(x, y) >= 0 and number(a,'jacobian') > 0, 'invalid real matrix element or Jacobian')
        limit = number(a,'soft_limit')
        if f == fractions[-1]:
            require(isclose(x,limit,rel_tol=2e-4), 'failed soft limit')
        out['max_pole_over_born'] = max(out['max_pole_over_born'], coefficients(a,'sum'))
        relative = abs(x-y)/max(x,y) if x or y else 0.
        probes.append(dict(zip(PROBES,[out['index'],out['group'],out['process'],z,boson,f,x,y,relative])))
    out['real_checks'] = len(probes)
    out['max_real_relative'] = max(r['relative_difference'] for r in probes)
    return probes


def check_jets(ref, data, out):
    record = json.loads((ref/'diagnostics.json').read_text())
    real, virt = record['real'], record['virtual']
    events = read_table(ref/'events.csv', ',')
    require(len(events) == out['angles'] == len({r['cosine'] for r in events}),
            'incomplete jet angular scan')
    control = read_table(ref/'averaged.csv', ',')
    n = len(events)
    require(len(control)==n and n>=2 and n%2==0, 'missing paired jet samples')
    cut = data['abs_cos_max']
    second, count = data.get('second_jet_fraction',1.), data.get('count_jets',False)
    require(type(count) is bool and .5 <= second <= 1 and (not count or second == 1),
            'invalid or conflicting jet cuts')
    energy, scale = data['energy_GeV'], data['model']['scale']
    norm = data['model']['alpha_s']/(2*pi)
    peak, poles, weights = 0., 0., []
    for j,(hc,mg) in enumerate(zip(events,control)):
        z = number(hc,'cosine')
        require(0<=z<cut and j//2<=z/(1-z)*(n//2)*(1-cut)/cut<j//2+1 and
                z==number(mg,'cosine') and number(hc,'energy')==number(mg,'energy')==energy
                and isclose(number(mg,'mu'),scale,rel_tol=1.e-12),'jet grid mismatch')
        born = number(mg,'born')
        require(born>0 and number(hc,'born')>0, 'nonpositive jet Born contribution')
        delta = max(abs(number(hc,k)-number(mg,l)) for k,l in
                    zip(('born','virt','pole','double'),('born','re','ir_re','ir2_re')))/born
        require(isclose(delta,number(hc,'max_error_over_B'),abs_tol=1.e-16),
                'inconsistent four-gluon point comparison')
        peak = max(peak, delta)
        # After adding the two beam and two final-state terms, the logs
        # of the soft slicing cutoff drop out of the single pole.
        t,u = (1-z)/2,(1+z)/2
        angular = 6*((1+u*u)*log(t)+(1+t*t)*log(u))/(1+t*t+u*u)
        c1 = norm*(22-angular+24*log(scale/energy))
        for v,p1,p2 in [(hc,'pole','double'),(mg,'ir_re','ir2_re')]:
            poles = max(poles,abs(number(v,p1)/number(v,'born')+c1),
                        abs(number(v,p2)/number(v,'born')+12*norm))
        weights.append((2 if count else 1)*number(mg,'re')*(1-z)**2/(1-cut))
    out['max_pole_over_born'] = poles
    require(peak < 2.e-8 and isclose(peak, number(virt,'max_error_over_B'), abs_tol=1.e-16),
            'four-gluon virtual check failed')
    err = sqrt(fsum((a-b)**2 for a,b in zip(weights[::2],weights[1::2])))/n
    require(isclose(fsum(weights)/n,number(virt,'mean'),rel_tol=1e-10,abs_tol=1e-12)
            and isclose(err,number(virt,'error'),rel_tol=1e-10,abs_tol=1e-12),
            'inconsistent jet angular integral')
    require(type(real['accepted']) is int and type(real['draws']) is int and
            number(real,'error') >= 0 and number(real,'max_real_relative') >= 0,
            'invalid jet sampling diagnostics')
    require(0 < real['accepted'] <= real['draws'] == out['angles']*out['real_per_angle'],
            'missing resolved event checks')
    phase = 389379338.*data['abs_cos_max']/(32*pi*data['energy_GeV']**2)
    rate = phase * fsum([number(real,k) for k in ('born','unresolved','hard')] + [number(virt,'mean')])
    error = phase * hypot(number(real,'error'), number(virt,'error'))
    require(isclose(rate,out['mg_pb'],rel_tol=1.e-10,abs_tol=1.e-10)
            and isclose(error,out['mg_error_pb'],rel_tol=1.e-10), 'inconsistent jet rate')
    out.update(virtual_checks=len(events), max_virtual_over_born=peak,
               real_checks=real['accepted'], max_real_relative=number(real,'max_real_relative'),
               notes='resolved jet checks in diagnostics.json')


def reference_rate(ref, out):
    reference, = read_table(ref/'rates.tsv')
    out.update(mg_pb=number(reference,'value_pb'), mg_error_pb=number(reference,'error_pb'),
               angles=int(reference['angles']), real_per_angle=int(reference['real_per_angle']))
    require(out['mg_error_pb'] > 0 and out['angles'] >= 2 and out['angles'] % 2 == 0
            and out['real_per_angle'] > 0,
            'invalid reference sampling')


def host_rates(host, out):
    tests = read_table(host/'rates.tsv')
    require(sorted(r['host'] for r in tests) == sorted(HOSTS), 'missing or duplicate survey')
    for row in tests:
        name = row['host']
        value, error, calls = number(row,'value_pb'), number(row,'error_pb'), int(row['calls'])
        require(row['process'] == out['process'] and error >= 0 and calls > 0, 'invalid '+name+' survey')
        out[name+'_pb'] = value
        out[name+'_error_pb'] = error
        out[name+'_calls'] = calls


def signed_components(host, data, out):
    """Rebuild each signed integral from the two nonnegative surveys."""
    require(data['sampling'] == 'signed smooth', 'expected signed radiation surveys')
    seed = data['seed']
    require(type(seed) is int and 1 <= seed <= 30080, 'invalid survey seed')
    seeds = {'positive':seed, 'negative':(seed+15039)%30080+1}
    components = {}
    for row in read_table(host/'components.tsv'):
        name, sign = row['host'], row['square']
        require(name in HOSTS and sign in seeds and (name, sign) not in components,
                'unexpected or duplicate signed component')
        value, error, calls = number(row,'pb'), number(row,'error_pb'), int(row['calls'])
        require(min(value,error) >= 0 and calls > 0 and int(row['seed']) == seeds[sign],
                'invalid '+name+' '+sign+' survey or seed')
        components[name,sign] = value,error,calls
    require(len(components) == len(HOSTS)*2, 'missing signed component')

    # The same resolved jet integral feeds both signs. Its sampling
    # uncertainty enters each recombined host rate exactly once.
    shared = 0.
    if out['group'] == 'fourgluon' or any(data.get(k) for k in ('tagged_jets','dressed_veto','resolved_jets')):
        record = json.loads((host/'radiation.json').read_text())
        shared = number(record, 'shared_sampling_error_pb')
        require(shared >= 0, 'negative resolved jet uncertainty')
    for name in HOSTS:
        a,b,n = components[name,'positive']
        c,d,m = components[name,'negative']
        require(isclose(a-c,out[name+'_pb'],rel_tol=1e-12) and
                isclose(hypot(b,d,shared),out[name+'_error_pb'],rel_tol=1e-12) and
                n+m == out[name+'_calls'], 'inconsistent signed rate, error or calls for '+name)


def pulls(out):
    for name in HOSTS:
        sigma = hypot(out[name+'_error_pb'],out['mg_error_pb'])
        require(sigma > 0, 'zero combined uncertainty')
        out[name+'_pull'] = (out[name+'_pb']-out['mg_pb'])/sigma
    out['max_abs_pull'] = max(abs(out[k+'_pull']) for k in HOSTS)


def check(i, group, legs, host, ref, args):
    out = dict(index=i, group=group, incoming_family=legs,
               host_job=host.parent.name if host else '', reference_job=ref.parent.name if ref else '',
               virtual_checks=0, real_checks=0, notes='')
    probes = []
    try:
        # Keep the available rate when the other side has not finished.
        inputs, missing = {}, []
        for label, path, load in [('host',host,host_rates), ('reference',ref,reference_rate)]:
            if path is None:
                missing.append(label)
                continue
            try:
                data = json.loads((path/'inputs.json').read_text())
                out['process'] = process(data,legs)
                inputs[label] = data
                load(path,out)
                if label == 'host':
                    signed_components(path,data,out)
            except FileNotFoundError as e:
                missing.append(str(e.filename))
        if missing:
            return dict(out,status='MISSING',notes=', '.join(missing)), probes
        data = inputs['host']
        same_inputs(physical(data),physical(inputs['reference']))
        pulls(out)
        if group == 'fourgluon':
            check_jet_resolution(data['abs_cos_max'], data['soft_slicing'],
                                 data['collinear_slicing'], data['jet_radius'])
            check_jets(ref,data,out)
        else:
            check_veto_reference(data)
            check_transfers(data['energy_GeV'], data['abs_cos_max'],
                            data['maximum_radiated_fraction'], data['masses'])
            out['max_pole_over_born'] = integration(ref,data,out)
            probes = radiation(host,ref,data,out)
            virtual_grid(ref,out)
        if (out['max_virtual_over_born'] >= 1e-7 or out['max_real_relative'] > args.real_rtol
                or out.get('max_pole_over_born',0) > 1e-7):
            out.update(status='FAILED', notes='virtual, real or pole residual')
        elif out['max_abs_pull'] > args.max_pull:
            out.update(status='REVIEW', notes='rate pull above threshold')
        else:
            out['status'] = 'PASS'
    except FileNotFoundError as e:
        out.update(status='MISSING', notes=str(e.filename))
    except (ValueError, TypeError, KeyError, OSError, ArithmeticError, IndexError) as e:
        out.update(status='INVALID', notes=str(e))
    return out, probes


def groups(table):
    for group in sorted({row['group'] for row in table}) + ['all']:
        rows = [r for r in table if group=='all' or r['group']==group]
        counts = Counter(r['status'].lower() for r in rows)
        result = dict(group=group, families=len(rows), real_checks=sum(r['real_checks'] for r in rows))
        for status in ('pass','invalid','missing','review','failed'):
            result[status] = counts[status]
        result['virtual_checks'] = sum(r['virtual_checks'] for r in rows)
        for metric in ('max_virtual_over_born','max_real_relative','max_pole_over_born','max_abs_pull'):
            result[metric] = max((r[metric] for r in rows if metric in r),default='')
        yield result


def benchmark_inputs(data):
    """The reference measurements use the model-1 input point of the published table."""
    m = data['model']
    values = [m['mz'], m['mw'], m['mh'], m['scale'], m['alpha'], m['alpha_s'], *m['fermions']]
    mz = 80.385/sqrt(1-.474**2)
    expected = [mz,80.385,125.,mz,.31333**2/(4*pi),1.117**2/(4*pi),
                172.5,4.2,1.3,.095,.00216,.00470,.0005,.105,1.777]
    require(len(values)==len(expected) and all(isclose(x,y,rel_tol=1.e-12)
            for x,y in zip(values,expected)), 'wrong benchmark model parameters')
    fields = dict(zip('tbcsudeml',expected[6:]))
    fields.update({'A':0.,'G':0.,'W+':expected[1],'W-':expected[1],'Z':mz,'h':125.,
                   'ne':0.,'nm':0.,'nl':0.})
    masses = [fields[p if p in fields else p.lower()] for p in data['legs']]
    require(len(data['masses'])==4 and all(isclose(x,y,rel_tol=1.e-12)
            for x,y in zip(data['masses'],masses)), 'wrong external masses for benchmark')


def benchmark_row(row, host, ref, settings):
    """Check the actual draws, including on split cluster runs without sampling.json."""
    require(row['status']=='PASS', 'incomplete benchmark')
    h = json.loads((host/'inputs.json').read_text())
    benchmark_inputs(h)
    jets = row['group']=='fourgluon'
    n = settings['reference_points']
    require(h['energy_GeV']==500 and h['abs_cos_max']==.8 and
            h.get('map_cut',False)==settings.get('map_cut',False), 'wrong benchmark cuts')
    for key in ('seed','points','iterations','jet_draws' if jets else 'radiation_samples'):
        require(h[key]==settings[key], 'unexpected benchmark '+key)
    if jets:
        require((h['jet_radius'],h['soft_slicing'],h['collinear_slicing'])==(.4,.001,1.e-6)
                and h.get('second_jet_fraction',1.)==1 and not h.get('count_jets',False),
                'wrong jet definition or slicing parameters')
    else:
        require(h['maximum_radiated_fraction']==.04 and
                not any(h.get(k) for k in ('tagged_jets','dressed_veto','resolved_jets','qcd_only')),
                'wrong radiation veto')
    grid = read_table(ref/('events.csv' if jets else 'integrand.csv'),',')
    rng = random.Random(settings['reference_seed'])
    require(row['virtual_checks']==n==len(grid), 'wrong benchmark grid size')
    for j,point in enumerate(grid):
        x = (j//2+rng.random())/(n//2)
        z = 4*x/(1+4*x) if jets else .8*(2*x-1)
        require(abs(number(point,'cosine')-z)<1.e-12, 'unexpected benchmark angular seed')
    rate, = read_table(ref/'rates.tsv')
    real_seed = int(rate['seed'])
    if jets:
        require(real_seed==settings['reference_seed'], 'wrong jet angular seed')
        real_seed = json.loads((ref/'diagnostics.json').read_text())['real']['seed']
        require(real_seed==(settings['reference_seed'] ^ 0x629ad73b) and
                n*int(rate['real_per_angle'])==h['jet_draws'], 'wrong resolved jet sample')
    else:
        require(real_seed==settings['reference_real_seed'] and
                int(rate['real_per_angle'])==settings['reference_samples'], 'wrong real sample')
    columns = ('index group incoming_family process n_calchep_pb n_calchep_error_pb '
               'MadEvent_pb MadEvent_error_pb mg_pb mg_error_pb n_calchep_calls MadEvent_calls '
               'n_calchep_pull MadEvent_pull virtual_checks max_virtual_over_born '
               'real_checks max_real_relative max_pole_over_born').split()
    result = {key:row[key] for key in columns}
    for key in ('points','iterations','seed','map_cut','radiation_samples','jet_draws',
                'reference_points','reference_seed','reference_samples'):
        result[key] = settings.get(key,False if key=='map_cut' else '')
    result['reference_real_seed'] = real_seed
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path,help='Directory containing families.tsv, reports/ and references/')
    p.add_argument('--output',type=Path)
    p.add_argument('--require-complete',action='store_true')
    p.add_argument('--benchmark-table',type=Path,metavar='FILE',
                   help='Require a complete validated benchmark with its exact grid and save a compact table')
    p.add_argument('--max-pull',type=float,default=4.)
    p.add_argument('--real-rtol',type=float,default=1e-7)
    args = p.parse_args()
    if any(not (isfinite(x) and x>0) for x in [args.max_pull,args.real_rtol]):
        p.error('Use positive finite thresholds')
    if args.benchmark_table and (args.real_rtol > 1e-7 or args.max_pull > 4):
        p.error('Cannot relax validation thresholds when writing a benchmark table')
    output = args.output or args.root/'validation.tsv'
    output.parent.mkdir(parents=True,exist_ok=True)
    hosts,refs = latest(args.root/'reports'), latest(args.root/'references')
    table,probes = [],[]
    survey = runpy.run_path(str(Path(__file__).with_name('radiation-survey.py')))
    entries = inventory(args.root)
    require([(group,legs) for _,group,legs in entries]==survey['families'](),
            'records do not match the model-1 radiation inventory')
    for i,group,legs in entries:
        row,values = check(i,group,legs,hosts.get(i),refs.get(i),args)
        table.append(row)
        probes.extend(values)
    report = list(groups(table))
    write_table(output,COLUMNS,table)
    write_table(output.with_name(output.stem+'-real.tsv'),PROBES,probes)
    write_table(output.with_name(output.stem+'-groups.tsv'),SUMMARY,report)
    print(' '.join(SUMMARY))
    for row in report:
        print(' '.join(str(row[k]) if row[k]!='' else '-' for k in SUMMARY))
    print('Detailed results in',output)
    if args.benchmark_table:
        if any(row['status']!='PASS' for row in table):
            return 1
        compact = []
        for row in table:
            i = row['index']
            settings = survey['benchmark_settings'](i,row['group'],row['incoming_family'])
            try:
                compact.append(benchmark_row(row,hosts[i],refs[i],settings))
            except (ValueError,TypeError,KeyError,OSError) as error:
                p.error(f'Index {i} does not reproduce --benchmark. {error}')
        write_table(args.benchmark_table,list(compact[0]),compact)
    return int(any(r['status'] not in ('PASS','MISSING') or
                   args.require_complete and r['status']!='PASS' for r in table))


if __name__ == '__main__':
    raise SystemExit(main())
