#!/usr/bin/env python3
"""Audit native calculations and compare signed totals with unmodified hosts."""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import re
import sys

import integrate
import massive
import audit
from run import ALPHA_S, MASS, MU, check

HOSTS = ('n_calchep', 'MadEvent')
LEPTONS = dict(e=.0005, m=.105, l=1.777)
ALL = {**MASS, **LEPTONS}
CHARGED = {*ALL, 'w+', 'w-'}


class Request:
    """A native calculation, including the crossing and the perturbative order."""
    def __init__(self, mode, index, task=None):
        self.mode = mode
        self.stable_soft = massive.ew_isr.stable_soft
        self.index = index
        if mode == 'quarks':
            from four_quarks import channels, terms
            self.group, self.a, self.b = list(channels())[index] if task is None else task
            a,b,c,d = terms.state(self.a,self.b,self.group)
            self.legs = (a,b.upper(),c,d.upper())
            self.order, self.cut = 'QED QCD', 'veto'
            self.command = (f'{a} {b}~ > {c} {d}~ QED=2 QCD='+
                            ('0' if self.group=='charged' else '2')+' [QED QCD]')
            self.keep_born = True
            self.name = f'{a} {b.upper()} -> {c} {d.upper()}'
            self.sectors, self.factor = 8, 1
            self.project_pair = massive.ew_isr.project_pair
            self.beam_map = massive.ew_isr.patch
            return
        if mode == 'neutral':
            case, self.order = integrate.TASKS[index]
            a, b, c = case
            self.legs = (a, b, c, c.upper())
            self.cut = 'veto'
            self.command = integrate.process(case, self.order)
        elif mode == 'gluon':
            import gluon_fks
            self.legs, self.cut, self.order = gluon_fks.TASKS[index]
            self.command = gluon_fks.command(self.legs, self.order)
        elif mode == 'massive':
            self.legs, self.cut, self.order = massive.TASKS[index] if task is None else task
            self.command = massive.command(self.legs, self.order)
        else:
            raise ValueError('Unknown beam set')
        a, b, c, d = self.legs
        self.keep_born = (self.order == 'QED' if self.cut=='inclusive' else
                          c.lower() not in MASS or self.order == 'QCD')
        self.name = f'{a} {b} -> {c} {d}'
        self.project_pair = massive.ew_isr.project_pair
        self.sectors = sum(self.radiates(x) for x in self.legs)
        self.beam_map = massive.ew_isr.patch if self.radiates(a) and self.order == 'QED' else None
        if mode == 'gluon' and self.order == 'QCD':
            self.beam_map = lambda folder, exponent: gluon_fks.gluon_beams.patch(
                folder, massive_partner=gluon_fks.has_massive_partner(self.legs))
        self.factor = 4 if a in massive.NEUTRINOS else 1

    def radiates(self, x):
        if x == 'G':
            return self.order == 'QCD'
        return x.lower() in (MASS if self.order == 'QCD' else CHARGED)

    def verify_soft(self, text):
        orders = range(2 if self.group=='charged' else 4)
        expected = sorted((2*i,6-2*i,j) for i in orders for j in range(1,9))
        checks = re.findall(r'Split-order\s+\d+: QCD:\s*(\d+); QED:\s*(\d+);\s*Soft test\s+(\d+) PASSED\.',text)
        check(sorted(tuple(map(int,x)) for x in checks) == expected, 'Incomplete split orders')

    def verify_export(self, folder, proc, setting):
        if any(p.lower() == 'e' for p in self.legs):
            check('function soft_dot(' in (folder/'SubProcesses/fks_singular.f').read_text(),
                  'Missing resolved electron eikonal')
        source = massive.measurement(self.legs, self.cut, self.order)
        check((folder/'Cards/tagged.f').read_text() == source, 'Unexpected measurement')
        integrate.check_measurement(folder, source)
        for k,v in dict(ptl=0., etal=-1., etaj=-1., mll=0., mll_sf=0., drll=0., drll_sf=0.).items():
            check(float(setting(k)) == v, 'Unexpected cut '+k)
        fks = (proc/'fks_info.inc').read_text()
        if self.mode == 'quarks':
            from four_quarks import routine
            for k,expected in [('I',[5]*8), ('J',[1,2,3,4]*2)]:
                text = audit.match('DATA FKS_'+k+r'_D\s*/([^/]+)/', fks)
                check(list(map(int,text.split(','))) == expected, 'Missing quark sectors')
            for i,key in [(1,'EXT_FFV1_'),(2,'EXT2_FFV1_')]:
                check((proc/f'matrix_{i}.f').read_text().count('CALL '+key) == 4,
                      'Incomplete radiation poles')
            check(routine(self.group,self.a,self.b) in (folder/'SubProcesses/BinothLHA.f').read_text(),
                  'Different four-quark insertion')
            return
        slots = massive.ordering(folder,self.legs) if self.mode in ('massive','gluon') else (1,2,3,4)
        if self.mode in ('massive','gluon'):
            inverse = 'call os_ew_shift(p(:,(/1,2,4,3/)),' in (folder/'SubProcesses/BinothLHA.f').read_text()
            check(inverse == (slots[2]==4), 'Incorrect local counterterm order')
        for key, expected in [('I', [5]*self.sectors),
                              ('J', [i for i,k in enumerate(slots, 1) if self.radiates(self.legs[k-1])])]:
            text = audit.match('DATA FKS_'+key+r'_D\s*/([^/]+)/', fks)
            check(sorted(map(int, text.split(','))) == expected, 'Different FKS sectors '+key)
        if self.cut=='inclusive':
            from inclusive_ct import routine
            check(routine(self.legs[0], self.legs[2], self.order) in
                  (folder/'SubProcesses/BinothLHA.f').read_text(), 'Wrong inclusive variation')
        if self.mode == 'gluon':
            from gluon_ct import routine
            a,b,q,_ = self.legs
            expected = routine(q,a+b,self.order)
            check(expected in (folder/'SubProcesses/BinothLHA.f').read_text(), 'Wrong gluon variation')
            if self.order == 'QCD':
                log = (proc/'test_ME.log').read_text()
                trials = re.findall(r'Sum of all orders:\s+Collinear test\s+(\d+) PASSED\.',log)
                initial = (a,b).count('G')
                check(trials == [str(j+1) for j in range(initial)] and 'FAILED.' not in log,
                      'Incoming collinear limit failure')
        fermions = sum(x.lower() in ALL and self.radiates(x) for x in self.legs)
        check((proc/'matrix_1.f').read_text().count('CALL EXT_FFV1_') == fermions,
              'Missing stable radiation pole')
        if self.factor != 1:
            # The native spin average counts two spin states for both beams.
            denom = audit.match(r'DATA IDEN_VALUES\s*/([^/]+)/', (proc/'born.f').read_text())
            check(list(map(int, denom.split(','))) == [self.factor]*self.sectors,
                  'Check incoming neutrino average')

    def verify_inputs(self, work, folder, banner, get):
        for name, mass in dict(MH=125., MW=80.385, MZ=MU).items():
            check(math.isclose(get('mdl_'+name+' ='), mass, rel_tol=1e-13), 'Wrong '+name)
        check(math.isclose(get('aEWM1 ='), 4*math.pi/.31333**2, rel_tol=1e-13), 'Incorrect charge')
        check(get('Renormalization scale fixed @') == MU, 'Wrong scale')
        if 'QCD' in self.order or self.mode == 'gluon':
            alpha = get('alpha_s value used for the virtuals is (for the first PS point):')
            check(math.isclose(alpha, ALPHA_S, rel_tol=1e-8), 'Incorrect strong coupling')
        if self.mode in ('massive', 'gluon'):
            import quark_r2
            if quark_r2.required(self.legs, self.order):
                quark_r2.verify(work, folder, self.legs)
        if self.order == 'QCD' and self.mode == 'neutral':
            field = self.legs[2]
            slot = integrate.fields(field, self.order)[0]
            check('import model loop_sm' in banner, 'Wrong strong model')
            for p in 'TZWH':
                check(get('mdl_W'+p+' =') == 0, 'Nonzero width')
            check(get('mdl_M'+slot+' =') == MASS[field] and get('mdl_ym'+slot+' =') == MASS[field],
                  'Incorrect mass or Yukawa')
        else:
            call = 'call four_shift' if self.mode=='quarks' else 'call os_ew_shift'
            check('EWR2-massive' in banner.replace('\\\n', '') and call in
                  (folder/'SubProcesses/BinothLHA.f').read_text(), 'Missing OS counterterm')
            for field, mass in ALL.items():
                x = 'ta' if field == 'l' else field
                y = dict(u='up', d='do', l='tau').get(field, field)
                check(get('mdl_M'+x+' =') == mass and get('mdl_ym'+y+' =') == mass,
                      'Incorrect mass or Yukawa '+field)
            if any(x.lower() == 'e' for x in self.legs):
                proc, = (folder/'SubProcesses').glob('P0_*')
                check((proc/'ewshell.f90').read_text().count('call olo_onshell(1d-9)') == 2,
                      'Electron threshold unresolved')


def combine(reqs, rows):
    check(len(reqs) == len(rows) and len({r['seed'] for r in rows}) == len(reqs),
          'Missing order or repeated seed')
    check(sum(r['born'] for r in rows) == 1, 'Missing or duplicated Born term')
    for q,r in zip(reqs, rows):
        check((q.name,q.order,q.keep_born) == (r['process'],r['order'],r['born']) and
              q.name == reqs[0].name and q.factor == reqs[0].factor, 'Mismatched observable')
    return (reqs[0].factor * math.fsum(r['signed_pb'] for r in rows),
            reqs[0].factor * math.hypot(*(r['error_pb'] for r in rows)))


def compare(req, path, value, err):
    data = json.loads((path/'inputs.json').read_text())
    if req.cut == 'inclusive':
        massive.inclusive.observable(data, req.name, req.legs[0], req.legs[2])
    else:
        check(data['status'] == 'available' and data['energy_GeV'] == 500 and
              tuple(data['legs']) == req.legs and data['incoming_count'] == 2 and
              data['abs_cos_max'] == .8 and data['maximum_radiated_fraction'] == .04 and
              data['widths'] == 0 and not data['pdf'], 'Mismatched observable')
        check(data['real_gluon'] == any(x.lower() in MASS for x in req.legs), 'Wrong QCD content')
    model = data['model']
    check(model['fermions'] == [ALL[x] for x in 'tbcsudeml'] and model['mh'] == 125 and
          model['mw'] == 80.385 and math.isclose(model['mz'], MU, rel_tol=1e-13) and
          model['scale'] == model['mz'] and math.isclose(model['alpha_s'], ALPHA_S, rel_tol=1e-13)
          and math.isclose(model['alpha'], .31333**2/(4*math.pi), rel_tol=1e-13), 'Different model')
    with (path/'rates.tsv').open() as f:
        rates = list(csv.DictReader(f, delimiter='\t'))
    check(len(rates) == 2 and {r['host'] for r in rates} == set(HOSTS), 'Need both exports')
    if req.cut=="inclusive":
        massive.inclusive.check_components(path,data,rates)
    out = req.verify_host(data) if hasattr(req,'verify_host') else {}
    for r in rates:
        k = r['host']
        x, dx = float(r['value_pb']), float(r['error_pb'])
        check(r['process'] == req.name and math.isfinite(x) and 0 < dx < math.inf and
              int(r['calls']) > 0, 'Invalid host estimate')
        out.update({k+'_pb':x, k+'_error_pb':dx, k+'_calls':int(r['calls']),
                    k+'_pull':(x-value)/math.hypot(dx, err)})
    return out


def table(path, rows):
    with path.open('w') as stream:
        columns = dict.fromkeys(k for r in rows for k in r)
        writer = csv.DictWriter(stream, columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode', choices=['neutral', 'massive', 'quarks', 'gluon'])
    p.add_argument('work', type=Path, help='numeric run ID / task index / reference project')
    p.add_argument('--hosts', type=Path, nargs='+', required=True, help='directories of user runs by task index')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--require-complete', action='store_true')
    args = p.parse_args()
    sizes = dict(neutral=len(integrate.TASKS), massive=len(massive.TASKS), quarks=27, gluon=60)
    count = sizes[args.mode]
    run(args, [Request(args.mode, i) for i in range(count)])


def run(args, requests):
    native, rows, hosts = [], [], {}
    for path in args.hosts:
        for rates in path.glob('*/rates.tsv'):
            with rates.open() as stream:
                first = next(csv.DictReader(stream, delimiter='\t'), None)
            if first:
                name = first['process']
                check(name not in hosts, 'Ambiguous host '+name)
                hosts[name] = rates.parent
    grouped = defaultdict(list)
    count = len(requests)
    check(count > 0 and len({q.index for q in requests}) == count, 'Repeated or empty task list')
    for item in requests:
        grouped[item.name].append(item)
    for name, reqs in grouped.items():
        results, issues = [], []
        summary = dict(process=name, status='pending', notes='', spin_factor=reqs[0].factor,
                       corrections='+'.join(sorted(q.order for q in reqs)))
        for req in reqs:
            jobs = [d for d in args.work.iterdir() if d.name.isdigit() and (d/str(req.index)).is_dir()]
            if not jobs:
                issues.append('missing '+req.order)
                continue
            last = max(jobs, key=lambda d:int(d.name))
            try:
                row = audit.audit(last/str(req.index), req)
                results.append(row)
                native.append(dict(run=last.name, index=req.index, **row))
            except (ValueError, OSError, IndexError, KeyError) as exc:
                issues.append(f'{req.order} {last.name}/{req.index} {exc}')
                summary['status'] = 'unverified'
        if not issues:
            value, err = combine(reqs, results)
            summary.update(native_pb=value, native_error_pb=err)
            if name in hosts:
                try:
                    summary.update(compare(reqs[0], hosts[name], value, err))
                    summary['status'] = ('review' if any(abs(summary[h+'_pull']) > 3 for h in HOSTS)
                                         else 'compared')
                except (ValueError, OSError, KeyError, TypeError) as exc:
                    issues.append(str(exc))
                    summary['status'] = 'unverified' if hasattr(reqs[0],'verify_host') else 'invalid'
            else:
                issues.append('missing host')
                if hasattr(reqs[0],'verify_host'):
                    summary['status'] = 'unverified'
        summary['notes'] = ' | '.join(issues)
        rows.append(summary)
    args.output.mkdir(exist_ok=True, parents=True)
    table(args.output/'orders.tsv', native)
    table(args.output/'comparison.tsv', rows)
    print(len(native), 'of', count, 'native contributions audited.', dict(Counter(r['status'] for r in rows)))
    if args.require_complete and any(r['status'] != 'compared' for r in rows):
        sys.exit(1)


if __name__ == '__main__':
    main()
