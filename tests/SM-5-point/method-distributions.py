#!/usr/bin/env python3
"""Compare signed five-point construction runs and test a selector on held-out families.

Run with a current-comparison.tsv file and an output directory. Pass --plot
to also draw the distributions (requires Matplotlib).
"""
import argparse
import csv
from collections import Counter, defaultdict
from itertools import combinations
import hashlib
import json
import math
from pathlib import Path
from statistics import median

METRICS = {
    'complexity': 'Expression complexity',
    'construction_s': 'Construction wall time',
    'construction_cpu_s': 'Construction CPU time',
    'peak_MB': 'Whole-process peak memory',
}


def write_table(path, rows):
    if rows:
        with path.open('w') as out:
            writer = csv.DictWriter(out, rows[0], delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)


def quantile(values, fraction):
    pos = (len(values) - 1) * fraction
    lo = int(pos)
    return values[lo] + (pos - lo) * (values[math.ceil(pos)] - values[lo])


def features(labels, model):
    particles = [model[name] for name in labels]
    vectors = [(p, name) for p, name in zip(particles, labels) if p['Spin2'] == 2]
    plus = sum(name.endswith('.+') for _, name in vectors)
    minus = sum(name.endswith('.-') for _, name in vectors)
    return {
        'fermions': sum(p['Spin2'] == 1 for p in particles),
        'massless fermions': sum(p['Spin2'] == 1 and p['Mass'] == '0' for p in particles),
        'massive vectors': sum(p['Mass'] != '0' for p, _ in vectors),
        'massless vectors': plus + minus,
        'minority vector helicity': min(plus, minus),
        'colored fermions': sum(p['Spin2'] == 1 and abs(p['ColorDimension']) > 1 for p in particles),
        'colored vectors': sum(abs(p['ColorDimension']) > 1 for p, _ in vectors),
        'distinct nonzero masses': len({p['Mass'] for p in particles if p['Mass'] != '0'}),
        'distinct particle species': len({min(name.split('.')[0], p['Antiparticle'].split('.')[0])
                                         for name, p in zip(labels, particles)}),
    }


def lower_amplitudes(directory, particles):
    """Read only cubic and quartic model entries. Never inspect the five-point answer."""
    couplings, quartics = defaultdict(set), {}
    for model, order in [('amps1.mdl', 3), ('amps2.mdl', 4)]:
        with (directory/model).open() as src:
            for line in src:
                fields = line.rstrip().split('|', 6)
                if len(fields) != 6:
                    continue
                legs = tuple(x.strip() for x in fields[:4] if x.strip())
                if len(legs) != order or any(leg not in particles for leg in legs):
                    continue
                factor, expr = fields[-2].strip(), fields[-1].strip()
                if '0' in (factor, expr):
                    continue
                if order == 4:
                    # A cheap proxy for the amount of algebra in the input to sewing.
                    quartics[tuple(sorted(legs))] = len(expr)
                else:
                    for k, leg in enumerate(legs):
                        couplings[tuple(sorted(legs[:k] + legs[k+1:]))].add(leg)
    return couplings, quartics


def cut_features(labels, model, lower):
    cubics, quartics = lower
    splits, poles, sources, null, scalars, spinors = [], 0, [], 0, 0, 0
    for left in combinations(range(len(labels)), 2):
        complement = [leg for i, leg in enumerate(labels) if i not in left]
        masses = set()
        for internal in cubics.get(tuple(sorted(labels[i] for i in left)), ()):
            particle = model[internal]
            right = tuple(sorted([*complement, particle['Antiparticle']]))
            if right not in quartics:
                continue
            sources.append(quartics[right])
            masses.add(particle['Mass'])
            null += particle['Mass'] == '0'
            scalars += particle['Spin2'] == 0
            spinors += particle['Spin2'] == 1
        if masses:
            splits.append(set(left))
            poles += len(masses)
    return {'pole count': poles, 'nonzero sewn inputs': len(sources),
            'multiple masses on a split': poles-len(splits),
            'compatible split pairs': sum(a.isdisjoint(b) for a,b in combinations(splits, 2)),
            'massless exchanges': null, 'scalar exchanges': scalars, 'fermion exchanges': spinors,
            'largest lower amplitude in characters': max(sources, default=0),
            'total lower amplitude in characters': sum(sources)}


def fit_tree(rows, keys, depth=3):
    # A tie is equally good for either route. Count an unresolved ordered result
    # as an ordinary win. Never learn from timing or scores in the test fold.
    balance = sum(label for _, label in rows)
    leaf = balance > 0
    if depth == 0 or abs(balance) == len(rows):
        return leaf
    best, gain = None, 0
    for key in keys:
        for split in sorted({values[key] for values, _ in rows})[:-1]:
            left = [r for r in rows if r[0][key] <= split]
            if min(len(left), len(rows) - len(left)) < 20:
                continue
            lsum = sum(label for _, label in left)
            # Reduction in squared error for labels -1, 0, +1.
            improvement = (lsum**2 / len(left) + (balance-lsum)**2 / (len(rows)-len(left))
                           - balance**2 / len(rows))
            if improvement > gain:
                gain = improvement
                best = key, split, left
    if best is None:
        return leaf
    key, split, left = best
    right = [r for r in rows if r[0][key] > split]
    return key, split, fit_tree(left, keys, depth-1), fit_tree(right, keys, depth-1)


def predict(tree, values):
    while not isinstance(tree, bool):
        key, split, left, right = tree
        tree = left if values[key] <= split else right
    return tree


def outcome(ordered, standard, key):
    if ordered['status'] != 'PASS':
        return -1
    if standard['status'] != 'PASS':
        return 1
    o, s = float(ordered[key]), float(standard[key])
    return (s > o) - (s < o)


def compare(table, inventory, models, output, plot, pole_audit=None):
    with table.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    pairs = defaultdict(dict)
    for row in rows:
        if row['method'] in pairs[row['case']]:
            raise ValueError('duplicate case and method: ' + row['case'])
        pairs[row['case']][row['method']] = row
    if any(set(pair) != {'ordered', 'standard'} or pair['standard']['status'] != 'PASS' for pair in pairs.values()):
        raise ValueError('this comparison needs a signed ordinary baseline for every case')
    output.mkdir(parents=True, exist_ok=True)
    if pole_audit:
        with pole_audit.open() as f:
            audited = {row['source']: row for row in csv.DictReader(f, delimiter='\t')}
        coverage = Counter()
        for case, pair in pairs.items():
            for method, row in pair.items():
                if row['status'] != 'PASS':
                    continue
                witness = audited[case + '/' + method]
                if (witness['particles'], witness['score'], witness['leaves']) != (
                        row['particles'], row['complexity'], row['leaves']):
                    raise ValueError('pole audit describes a different formula for ' + case)
                if int(witness['bad']):
                    row['status'] = 'NONPHYSICAL'
            coverage[(pair['ordered']['status'] == 'PASS', pair['standard']['status'] == 'PASS')] += 1
        write_table(output/'pole-coverage.tsv', [
            dict(ordered_physical=o, ordinary_physical=s, cases=n)
            for (o, s), n in sorted(coverage.items())])
    cases = {c['ID']: c for c in inventory['Cases']}
    families = {f['ID']: f['RepresentativeFamilyID'] for f in inventory['Families']}
    lower = lower_amplitudes(models, inventory['Particles'])
    records = []
    for case, pair in pairs.items():
        o, s = pair['ordered'], pair['standard']
        if any(o[k] != s[k] for k in ('particles', 'seed', 'points')):
            raise ValueError('mismatched comparison settings for ' + case)
        c = cases[case]
        family = families[c['FamilyID']]
        fold = int(hashlib.sha256(family.encode()).hexdigest(), 16) % 10
        descriptor = features(c['Particles'], inventory['Particles'])
        external_keys = tuple(descriptor)
        descriptor.update(cut_features(c['Particles'], inventory['Particles'], lower))
        records.append((o, s, descriptor, fold))
    summary, sectors, decisions, curves = [], [], [], {}
    pilot_results = []
    for key in METRICS:
        comparable = [row for row in records
                      if (row[0]['status'] == 'PASS' or row[1]['status'] == 'PASS')
                      and (key == 'complexity' or row[0]['workers'] == row[1]['workers'])]
        for sector in ['Overall'] + sorted({o['sector'] for o, _, _, _ in records}):
            group = [(o, s) for o, s, _, _ in comparable if sector == 'Overall' or o['sector'] == sector]
            paired = [(float(o[key]), float(s[key])) for o, s in group
                      if o['status'] == s['status'] == 'PASS' and o[key] and s[key]]
            ratios = sorted(o/s for o, s in paired if s > 0)
            if not ratios:
                continue
            row = dict(metric=key, sector=sector, cases=len(group), paired=len(paired), ratios=len(ratios),
                       ordered_lower=sum(o<s for o,s in paired), equal=sum(o==s for o,s in paired),
                       ordered_higher=sum(o>s for o,s in paired), ordered_median=median(o for o,s in paired),
                       ordinary_median=median(s for o,s in paired))
            for p in (10, 25, 50, 75, 90, 95):
                row['p'+str(p)] = round(quantile(ratios, p/100), 5)
            row['at_most_half'] = sum(r <= .5 for r in ratios)
            row['at_least_twice'] = sum(r >= 2 for r in ratios)
            if sector == 'Overall':
                curves[key] = ratios
                summary.append(row)
            else:
                sectors.append(row)
        for description, keys in [('external particles', external_keys), ('particles and lower amplitudes', records[0][2])]:
            counts = Counter()
            for fold in range(10):
                training = [(f, outcome(o,s,key)) for o,s,f,k in comparable if k != fold and o['status'] != 'PENDING']
                tree = fit_tree(training, keys)
                for o,s,f,k in comparable:
                    if k != fold or o['status'] == 'PENDING':
                        continue
                    y = outcome(o,s,key)
                    choose = predict(tree, f)
                    counts['cases'] += 1
                    counts['chose_ordered'] += choose
                    counts['unresolved_ordered_choices'] += choose and o['status'] != 'PASS'
                    counts['correct_or_tied'] += (y >= 0 if choose else y <= 0)
                    counts['always_ordinary_correct_or_tied'] += y <= 0
                    counts['always_ordered_correct_or_tied'] += y >= 0
            decisions.append(dict(metric=key, inputs=description, **counts))
        # In a sweep the explicitly declared flavor representative can be measured
        # first. Test its preference on every *other* member, never on itself.
        pilots = {o['case']: (o, st) for o, st, _, _ in comparable
                  if o['status'] != 'PENDING' and cases[o['case']]['IsRepresentative']}
        counts = Counter()
        pilot_ids = set()
        for o, st, _, _ in comparable:
            rep = cases[o['case']]['RepresentativeID']
            if rep == o['case'] or rep not in pilots or o['status'] == 'PENDING':
                continue
            pilot_ids.add(rep)
            choose = outcome(*pilots[rep], key) > 0
            y = outcome(o, st, key)
            counts['cases'] += 1
            counts['chose_ordered'] += choose
            counts['unresolved_ordered_choices'] += choose and o['status'] != 'PASS'
            counts['correct_or_tied'] += y >= 0 if choose else y <= 0
            counts['always_ordinary_correct_or_tied'] += y <= 0
            counts['always_ordered_correct_or_tied'] += y >= 0
        pilot_results.append(dict(metric=key, measured_representatives=len(pilot_ids), **counts))
    write_table(output/'flavor-pilot.tsv', pilot_results)
    write_table(output/'distributions.tsv', summary)
    write_table(output/'sectors.tsv', sectors)
    write_table(output/'held-out-selection.tsv', decisions)
    if plot:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        keys = ['complexity', 'construction_s', 'peak_MB']
        fig, axes = plt.subplots(3, 1, figsize=(8.2, 7.5), layout='constrained')
        for ax, key, color in zip(axes, keys, ['#245d82', '#9c4a27', '#356541']):
            values = curves[key]
            positive = [v for v in values if v > 0]
            below = len(values)-len(positive)
            ax.step(positive, [(below+i+1)/len(values) for i in range(len(positive))],
                    where='post', color=color, linewidth=2)
            ax.set_xscale('log', base=2)
            ax.axvline(1, color='0.35', linestyle='--', linewidth=1)
            ax.axhline(.5, color='0.7', linestyle=':', linewidth=1)
            ax.set_ylabel('Fraction of cases')
            ax.set_title(METRICS[key] + '   ·   median %.2f×' % median(values), loc='left', fontsize=11)
            ax.grid(axis='x', alpha=.15)
            ax.set_ylim(0,1.02)
        axes[-1].set_xlabel('Ordered / ordinary   (1 = equal)')
        title = 'Five-point Standard Model amplitudes'
        if pole_audit:
            title += ' with physical poles in both forms'
        fig.suptitle(title, fontweight='bold')
        fig.savefig(output/'ordered-vs-ordinary.pdf')
        plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('comparison', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--plot', action='store_true')
    parser.add_argument('--pole-audit', type=Path,
                        help='tab-separated expression audit with source (case/method), particles, score, leaves and bad')
    parser.add_argument('--models', type=Path, default=Path(__file__).resolve().parents[2]/'models',
                        help='model directory used for the measured runs')
    args = parser.parse_args()
    inventory = json.loads(Path(__file__).with_name('inventory.json').read_text())
    compare(args.comparison, inventory, args.models, args.output, args.plot, args.pole_audit)
