#!/usr/bin/env python3
"""Compare signed five-point construction runs and test a selector on held-out families.

Run with a current-comparison.tsv file and an output directory. Pass --plot
to write a histogram preview and a PDF with histograms and cumulative
distributions. The dashed vertical lines mark the medians (requires Matplotlib).
Use --split-poles with the archived benchmarks/data/sm-five-point-methods.tsv
to plot the completed inventory grouped by the denominators actually displayed.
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


def plot_distributions(curves, output, physical_only=False, *, subtitle=None, scale_curves=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    bar, ink, accent, equal = '#32778a', '#17313c', '#ae3d24', '#526169'
    if subtitle is None:
        subtitle = ('Physical poles in both expressions' if physical_only else
                    'All expressions passing both signed comparisons')
    stem = output / 'ordered-vs-ordinary'
    with PdfPages(stem.with_suffix('.pdf')) as pdf:
        for cumulative in (False, True):
            fig, axes = plt.subplots(2, 2, figsize=(12, 7.8))
            fig.subplots_adjust(left=.08, right=.975, top=.81, bottom=.12,
                                wspace=.24, hspace=.52)
            fig.text(.08, .947, 'Ordered vs. ordinary construction', fontsize=22,
                     weight='bold', color=ink)
            fig.text(.08, .905, 'Five-point SM amplitudes  |  ' + subtitle, fontsize=12, color=ink)
            handles = [Line2D([], [], color=accent, ls='--', lw=2, label='Median'),
                       Line2D([], [], color=equal, lw=1, label='Equal (1×)')]
            fig.legend(handles=handles, loc='upper right', bbox_to_anchor=(.98, .976),
                       frameon=False, ncol=2)
            for ax, (key, label) in zip(axes.flat, METRICS.items()):
                values = np.sort(curves.get(key, []))
                ax.set_title(label, fontsize=13, weight='bold', loc='left', color=ink, pad=24)
                if not len(values):
                    ax.set_axis_off()
                    ax.text(.5, .5, 'No paired ratios', ha='center', transform=ax.transAxes)
                    continue
                positive = np.log2(values[values > 0])
                zeros = len(values) - len(positive)
                mid = median(values)
                # Work in octaves so a factor of two occupies the same width on either side of 1.
                scale = positive if scale_curves is None else np.log2(
                    [x for x in scale_curves[key] if x > 0])
                lo = min(0, math.floor(scale.min())) if len(scale) else 0
                hi = max(0, math.ceil(scale.max())) if len(scale) else 0
                if lo == hi:
                    lo, hi = lo - 1, hi + 1
                span = hi - lo
                bins = min(120, max(28, 6 * span))
                edges = np.linspace(lo, hi, bins + 1)
                # Reserve a separate position for measured zeros, which have no logarithm.
                zero_gap = max(.5, span * .10)
                zero_at = lo - zero_gap
                left = zero_at - .35 * zero_gap if zeros else lo
                right = hi + .025 * span
                if cumulative:
                    points = np.r_[np.full(zeros, zero_at), positive]
                    ax.step(np.r_[left, points, right], np.r_[0, np.arange(1, len(values)+1), len(values)]
                            * 100 / len(values), where='post', color=bar, lw=2)
                    ax.set_ylim(0, 104)
                else:
                    counts, _ = np.histogram(positive, edges)
                    ax.bar(edges[:-1], 100*counts/len(values), width=.94*np.diff(edges),
                           align='edge', color=bar)
                    if zeros:
                        ax.bar(zero_at, 100*zeros/len(values), width=.94*(edges[1]-edges[0]), color=bar)
                        ax.annotate(f'{zeros} at 0', (zero_at, 100*zeros/len(values)),
                                    xytext=(0, 5), textcoords='offset points', ha='center', fontsize=8)
                stride = max(1, math.ceil((span + 1) / 7))
                ticks = [k for k in range(lo, hi + 1) if k % stride == 0]
                labels = [str(2**k) if k >= 0 else f'1/{2**(-k)}' for k in ticks]
                ax.set_xticks(([zero_at] if zeros else []) + ticks,
                              (['0'] if zeros else []) + labels)
                ax.set_xlim(left - span*.014, right)
                ax.axvline(0, color=equal, lw=1)
                ax.axvline(math.log2(mid) if mid > 0 else zero_at, color=accent,
                           ls='--', lw=2, dash_capstyle='butt')
                ax.text(0, 1.035, f'Median {mid:.3g}×   ·   n = {len(values):,}',
                        transform=ax.transAxes, color=accent, fontsize=10)
                ax.set_ylabel('Cumulative share' if cumulative else 'Share of cases', fontsize=10)
                ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
                ax.yaxis.set_major_formatter(StrMethodFormatter('{x:g}%'))
                ax.set_axisbelow(True)
                ax.grid(axis='y', color='#dbe3e5', lw=.7)
                ax.spines[['top', 'right']].set_visible(False)
                ax.spines[['bottom', 'left']].set_color('#a9b7bb')
                ax.tick_params(length=3, color='#a9b7bb', labelsize=9)
            fig.text(.51, .034, 'Ordered / ordinary   ·   Ratios below 1 favor ordered',
                     ha='center', fontsize=12, color=ink)
            pdf.savefig(fig)
            if not cumulative:
                fig.savefig(stem.with_suffix('.png'), dpi=155)
            plt.close(fig)


def split_poles(table, inventory, output, plot):
    """Pair like-for-like measurements and partition by the two expression audits."""
    pairs = defaultdict(dict)
    with table.open() as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            case, method = row['case'], row['method']
            if method in pairs[case]:
                raise ValueError(f'Duplicate {method} measurement for {case}')
            pairs[case][method] = row
    cases = {c['ID']: ','.join(c['Particles']) for c in inventory['Cases']}
    if cases.keys() != pairs.keys():
        raise ValueError('The measurements must cover the entire five-point SM inventory')

    titles = {'all-signed': 'All signed comparisons',
              'physical-poles': 'Only physical poles in both expressions',
              'with-spurious': 'Spurious denominators in one or both expressions'}
    curves = {group: {key: [] for key in METRICS} for group in titles}
    totals = Counter()
    coverage = Counter()
    for case, methods in pairs.items():
        if set(methods) != {'ordered', 'standard'}:
            raise ValueError(f'Missing construction method for {case}')
        ordered, ordinary = methods['ordered'], methods['standard']
        if any(r['status'] != 'PASS' or r['particles'] != cases[case] for r in methods.values()):
            raise ValueError(f'Missing signed result for {case}')
        if ordered['points'] != ordinary['points']:
            raise ValueError(f'Different validation sample counts for {case}')
        flags = tuple(int(r['nonphysical_denominators']) > 0 for r in (ordered, ordinary))
        coverage[flags] += 1
        groups = ['all-signed', 'with-spurious' if any(flags) else 'physical-poles']
        totals.update(groups)
        matched = all(ordered[k] == ordinary[k] for k in ('seed', 'workers'))
        for key in METRICS:
            if (key != 'complexity' and not matched) or not ordered[key] or not ordinary[key]:
                continue
            num, den = float(ordered[key]), float(ordinary[key])
            # A zero ordinary score gives an undefined ratio. A rounded zero
            # time gives no measured speedup in either direction.
            if den == 0 or (num == 0 and key != 'complexity'):
                continue
            for group in groups:
                curves[group][key].append(num / den)
    output.mkdir(parents=True, exist_ok=True)
    write_table(output/'pole-coverage.tsv', [
        dict(ordered_spurious=o, ordinary_spurious=s, cases=n)
        for (o, s), n in sorted(coverage.items())])
    stats = []
    for group, title in titles.items():
        for key, ratios in curves[group].items():
            if ratios:
                values = sorted(ratios)
                stats.append(dict(group=group, metric=key, cases=totals[group], ratios=len(values),
                                  below=sum(v < 1 for v in values), equal=values.count(1),
                                  above=sum(v > 1 for v in values), p10=quantile(values, .1),
                                  median=median(values), p90=quantile(values, .9)))
        if plot and totals[group]:
            directory = output / group
            directory.mkdir(exist_ok=True)
            plot_distributions(curves[group], directory, subtitle=f'{title}  ({totals[group]:,} cases)',
                               scale_curves=curves['all-signed'])
    write_table(output/'distributions.tsv', stats)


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
        plot_distributions(curves, output, pole_audit is not None)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('comparison', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--plot', action='store_true')
    grouping = parser.add_mutually_exclusive_group()
    grouping.add_argument('--split-poles', action='store_true',
                          help='group a complete signed table with a nonphysical_denominators column by pole content')
    grouping.add_argument('--pole-audit', type=Path,
                        help='tab-separated expression audit with source (case/method), particles, score, leaves and bad')
    parser.add_argument('--models', type=Path, default=Path(__file__).resolve().parents[2]/'models',
                        help='model directory used for the measured runs')
    args = parser.parse_args()
    inventory = json.loads(Path(__file__).with_name('inventory.json').read_text())
    if args.split_poles:
        split_poles(args.comparison, inventory, args.output, args.plot)
    else:
        compare(args.comparison, inventory, args.models, args.output, args.plot, args.pole_audit)
