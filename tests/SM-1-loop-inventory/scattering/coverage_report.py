#!/usr/bin/env python3
"""Join audited *physical* reactions. No missing file implies agreement."""
import argparse
from collections import Counter
from itertools import combinations
import csv
import json
import math
from math import isfinite
from pathlib import Path
import re
import sys
import tarfile

from inventory import table, key, crossed, check
from inclusive import cases, check_signed_components

BASE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BASE/'finite-scattering'))
sys.path.insert(0, str(BASE.parent.parent/'csource/sm_loop_hosts'))
from sector import ZERO, channels, weight

NULLS = {' '.join(sorted(crossed(row.split()))) for row in ZERO}


def identity(name):
    a, b = name.split(' -> ')
    check(len(a.split()) == len(b.split()) == 2, 'Expected two particles on each side')
    return key((a+' '+b).split())


def reaction(name):
    return name[:2] + ['->'] + name[2:]


def index():
    """Map every family to a single, declared physical reaction."""
    canonical = {}
    def record(labels, program):
        family = ' '.join(sorted(crossed(labels)))
        check(family not in canonical, 'Duplicate primary reaction '+family)
        canonical[family] = (' '.join(reaction(labels)), program)
    for legs in channels():
        record(legs.split(), 'zero' if legs in ZERO else 'finite')
    for _, a, b in cases():
        record([a, a.capitalize(), b, b.capitalize()], 'inclusive')
    for row in table(BASE/'radiation-rates.tsv'):
        # Use this table strictly as an inventory, never as results.
        record(row['process'].replace(' -> ', ' ').split(), 'radiation')
    actual = {r['family'] for r in table(BASE/'four-point.tsv') if r['role']!='one-adjoint'}
    check(set(canonical) == actual and len(actual) == 297, 'Family inventory mismatch')
    return canonical


def inventory(rows):
    primary = index()
    items = {}
    roles = {r['family']:r['role'] for r in table(BASE/'four-point.tsv')}
    for row in rows:
        label = row['process']
        k = identity(label)
        check(k not in items and key(crossed(row['all_incoming'].split())) == k, 'Bad crossing '+label)
        f = row['family']
        check(' '.join(sorted(row['all_incoming'].split())) == f, 'Wrong family '+f)
        check(roles[f]==row['role'], 'Bad classification '+f)
        if row['role']=='one-adjoint':
            kind = 'color control'
        else:
            name, program = primary[f]
            kind = program if identity(name) == k else 'other crossing'
        items[k] = dict(family=f, process=label, category=kind, default_host=row['host_status'],
                        strict_host=row.get('initial_pair','not inspected'),
                        point='pending', integrated='pending', reference='', notes='')
        if kind=='color control':
            items[k].update(point='excluded by color', integrated='inapplicable')
        elif row['host_status']=='unavailable':
            items[k].update(notes=row['reason'])
    check(Counter(d['category'] for d in items.values()) ==
          Counter({'radiation':197,'inclusive':45,'finite':49,'zero':6,
                   'color control':198,'other crossing':1256}), 'Missing reaction(s)')
    return items


def inclusive_points(items, locations):
    """Require all matching standalone EW and, for quarks, strong comparisons."""
    probes = set()
    patterns = (r'1344 signed amplitudes, 84 spin averages',
                r'396 records.*108 records', r'1152 MadLoop polarized results',
                r'288 MadLoop polarized results')
    for channel, folder in enumerate(locations):
        path = folder/'check.txt'
        if not path.is_file():
            continue
        text = path.read_text()
        errors = re.findall(r'(?:max(?:imum)?) scaled (?:discrepancy|error) ([0-9.+eE-]+)', text, re.I)
        if not re.search(patterns[channel],text) or not errors:
            continue
        check(all(0<=float(x)<1e-8 for x in errors), 'Failed standalone point test')
        fname = ('neutrino-' if channel==3 else '')+'averaged.csv'
        groups = {}
        with (folder/fname).open() as f:
            for r in csv.DictReader(f):
                pair = (r.get('beam',r.get('lepton')), r.get('field',r.get('quark')))
                groups.setdefault(pair,set()).add(tuple(float(r[k]) for k in ('energy','cosine','mu')))
                check(all(isfinite(float(r[k])) for k in ('born','ir_re','ir_im','re','im')),
                      'Nonfinite comparison')
        for pair, grid in groups.items():
            check(len(grid)==4 and len({p[:2] for p in grid})==2 and len({p[2] for p in grid})==2,
                  'Incomplete inclusive grid')
            probes.add((channel,*pair))
    for _,a,b in cases():
        i = int(a.startswith('n'))
        d = items[key([a,a.capitalize(),b,b.capitalize()])]
        if (i,a,b) in probes and (b not in 'udcstb' or (i+2,a,b) in probes):
            d['point']='compared'


def inverse_points(items, rows):
    for r in rows:
        d = items[identity(r['process'])]
        check(d['category']=='other crossing' and d['point']=='pending', 'Repeated inverse result')
        # Four angular/scale samples with exactly one physical helicity
        # for each massless chiral neutrino, two for each massive fermion.
        labels=d['family'].split()
        check(all(t.lower() in ('ne','nm','nl',*'emludcstb') and t!='G' for t in labels),
              'Expected four fermions')
        count=4*math.prod(1 if t.lower() in ('ne','nm','nl') else 2 for t in labels)
        check(r['status']=='compared' and int(r['fixed_spin_count'])==count and
              int(r['average_count'])==4 and 0<=float(r['max_scaled_error'])<2e-10,
              'Invalid inverse comparison')
        d.update(point='compared', fixed_spin_count=count, average_count=4, max_scaled_error=r['max_scaled_error'])


AWAITING_DIRECT = 'Reverse CPT and real radiation passed. Awaiting direct MadLoop.'


def annihilation_points(items, rows):
    # A CPT transformation relates the two-body terms to their reverse
    # grids. Radiation must have been evaluated with the actual beams.
    from annihilation import catalog
    targets = catalog()
    seen = set()
    for r in rows:
        i = int(r['index'])
        k = identity(r['process'])
        check(i in targets and key(targets[i][2])==k and i not in seen,
              'Wrong or duplicate annihilation record')
        seen.add(i)
        d = items[k]
        check(d['category']=='other crossing' and d['point']=='pending',
              'Annihilation already tested')
        if r['status']!='compared':
            check(r['status'] in ('pending','unverified'),'Unknown annihilation status')
            if r['status']=='unverified':
                d.update(point='review', point_notes=r['notes'])
            continue
        angles = int(r['angles'])
        real = 12 if any(t.lower() in tuple('udscbt') for t in targets[i][2][:2]) else 6
        check(angles>=4 and angles%2==0 and int(r['real_count'])==real,
              'Incomplete annihilation tests')
        for field in ('max_virtual_over_born','max_real_relative','max_pole_over_born'):
            check(0<=float(r[field])<1e-7,'Failed annihilation comparison')
            d[field] = r[field]
        d.update(virtual_checks=angles,real_checks=real,point_notes=AWAITING_DIRECT)


def direct_annihilation(items, rows):
    """Recompute the direct residuals without giving the inverse project a second vote."""
    from annihilation import catalog
    require_rows = 'Missing direct annihilation probes'
    check(rows, require_rows)
    i = int(rows[0]['index'])
    legs = catalog()[i][2]
    d = items[key(legs)]
    check(d.get('point_notes')==AWAITING_DIRECT and
          d.get('point')=='pending' and len(rows)==d['virtual_checks'],require_rows)
    seen=set()
    worst=0.
    for r in rows:
        z=float(r['cosine'])
        check(int(r['index'])==i and identity(r['process'])==key(legs) and
              z not in seen and abs(z)<.8,'Wrong direct reaction or duplicate angle')
        seen.add(z)
        colored=legs[0].lower() in tuple('udscbt')
        check(colored == bool(r.get('QCD_code')) and
              all(int(r[k+'_code'])//10==32 for k in (('QED','QCD') if colored else ('QED',))),
              'Missing direct order or wrong precision')
        norm=float(r['native_born'])
        check(math.isfinite(norm) and norm>0,'Expected positive Born at native point')
        for k in ('born','pole','virtual'):
            error=abs(float(r['spinas_'+k])-float(r['native_'+k]))/norm
            check(math.isfinite(error) and math.isclose(error,float(r[k+'_error']),
                                                        rel_tol=1e-10,abs_tol=1e-18),
                  'Wrong direct residual')
            worst=max(worst,error)
    d.update(point='compared',direct_annihilation_points=len(seen),direct_annihilation_max=worst,
             point_notes='Direct MadLoop, reverse CPT, and real radiation')
    if worst>=1e-7:
        d.update(point='review',point_notes='Direct MadLoop needs review')


def transfer_points(items, rows):
    # Resolve the physical daughters independently of the exported
    # process manifest. An elastic replay cannot validate a W transfer.
    sys.path.insert(0, str(BASE/'scattering'/'weak-fks'))
    from weak_channels import channels as weak_channels
    weak = set(weak_channels())
    for r in rows:
        k=identity(r['process'])
        d=items[k]
        check(d['category']=='other crossing' and d['point']=='pending',
              'Repeated or primary fermion transfer')
        n,f,to,n2,f2=r['process'].split()
        colored=n.lower() in tuple('udscbt') and f.lower() in tuple('udscbt')
        charged=colored or n.lower() in tuple('eml')
        if (n,f,n2,f2) in weak:
            check(to=='->' and k[0]!=k[1], 'Wrong charged-current transfer')
            spins=64 if colored else 32 if f.lower() in tuple('udscbt') else 16
            signed=6*spins if colored else spins
        else:
            check((charged or n.lower() in ('ne','nm','nl')) and (n.lower()!=f.lower() or n==f) and
                  f.lower() in tuple('emludscbt') and
                  to=='->' and (n,f)==(n2,f2) and k[0]==k[1], 'Wrong transfer reaction')
            spins=64 if charged else 16
            signed=6*spins if colored else spins
        check(r['status']=='compared' and int(r['fixed_spin_count'])==spins and
              int(r['average_count'])==4 and int(r['signed_count'])==signed and
              0<=float(r['max_scaled_error'])<(2e-10 if colored else 1e-8),'Missing fermion transfer evidence')
        d.update(point='compared',fixed_spin_count=spins,average_count=4,signed_count=signed,
                 max_scaled_error=r['max_scaled_error'],
                 point_notes='MadLoop and signed amplitudes')


def w_points(items,rows):
    """Charged-boson virtual grids are independent of the real-emission survey."""
    states={'A':2,'Z':3,'h':1,'W+':3,'W-':3}
    for r in rows:
        legs=r['process'].replace(' -> ',' ').split()
        k=identity(r['process'])
        d=items[k]
        incoming=crossed(legs)
        check(d['category']=='other crossing' and d['point']=='pending' and
              all(f in states for f in legs) and 'W+' in incoming and
              incoming.count('W+')==incoming.count('W-') and
              set(legs[2:])!={'W+','W-'},
              'Repeated or invalid charged-boson virtual grid')
        spins=16*math.prod(states[f] for f in legs)
        check(r['status']=='compared' and int(r['fixed_spin_count'])==spins and
              int(r['average_count'])==16 and 0<=float(r['max_scaled_error'])<2.e-8,
              'Missing W-boson helicity evidence')
        d.update(point='compared',fixed_spin_count=spins,average_count=16,virtual_checks=16,
                 max_scaled_error=r['max_scaled_error'],
                 point_notes='Direct MadLoop complex W interference, virtual only')


def compton_points(items,rows):
    count={'A':2,'Z':3,'h':1,'W+':3,'W-':3}
    def spins(field):
        return 1 if field.lower() in ('ne','nm','nl') else 2
    for r in rows:
        a,f,to,b,g=r['process'].split()
        d=items[identity(r['process'])]
        charged=a.startswith('W') or b.startswith('W')
        fermions=tuple('emludscbt')+('ne','nm','nl')
        check(a in count and b in count and f.lower() in fermions and g.lower() in fermions
              and (charged or (f==g and spins(f)==2))
              and to=='->' and d['category']=='other crossing' and d['point']=='pending',
              'Repeated or invalid Compton grid')
        # Four energy/scale settings. Only active neutrino helicities contribute.
        required=4*count[a]*count[b]*spins(f)*spins(g)
        check(r['status']=='compared' and int(r['fixed_spin_count'])==required and
              int(r['average_count'])==4 and 0<=float(r['max_scaled_error'])<1e-8,
              'Missing Compton helicity evidence')
        d.update(point='compared',fixed_spin_count=required,average_count=4,
                 max_scaled_error=r['max_scaled_error'],
                 point_notes='Direct MadLoop complex interference in the physical order')


def quark_lepton_points(items,rows):
    for r in rows:
        d=items[identity(r['process'])]
        q,bar,_,f,anti=r['process'].split()
        check(q in tuple('udscbt') and bar==q.upper() and
              f in ('e','m','l','ne','nm','nl') and anti==f.capitalize()
              and d['category']=='other crossing' and d['point']=='pending',
              'Repeated or invalid quark annihilation')
        fixed=16 if f.startswith('n') else 64
        check(r['status']=='compared' and int(r['fixed_spin_count'])==fixed and
              int(r['average_count'])==4 and 0<=float(r['max_scaled_error'])<1e-8,
              'Incomplete lepton helicity evidence')
        d.update(point='compared',fixed_spin_count=fixed,average_count=4,
                 max_scaled_error=r['max_scaled_error'],
                 point_notes='Direct quark-beam MadLoop interferences with physical initial color average')


def gluon_points(items,rows):
    # Require the double pole for the external gluon on either side of
    # the reaction and each physical polarization of both bosons.
    states={'G':2,'A':2,'Z':3,'W+':3,'W-':3,'h':1}
    for r in rows:
        k=identity(r['process'])
        d=items[k]
        legs=r['process'].replace(' -> ',' ').split()
        bosons=[b for b in legs if b in states]
        quarks=[q for q in legs if q.lower() in tuple('udcsbt')]
        check('G' in bosons and len(bosons)==len(quarks)==2
              and d['category']=='other crossing' and d['point']=='pending',
              'Repeated or invalid quark-gluon crossing')
        fixed=16*states[bosons[0]]*states[bosons[1]]
        check(r['status']=='compared' and int(r['fixed_spin_count'])==fixed and
              int(r['average_count'])==4 and 0<=float(r['max_scaled_error'])<1e-8,
              'Missing quark-gluon helicity evidence')
        d.update(point='compared',fixed_spin_count=fixed,average_count=4,
                 max_scaled_error=r['max_scaled_error'],
                 point_notes='MadLoop Born, complex QCD double pole, EW and QCD single poles and finite interferences')


def constant_survey(r, label, value, calls):
    # Only the finite two-body audit can issue this evidence. A zero error
    # from a signed, real-radiation or independent native run stays invalid.
    expected = float(r.get('constant_pb') or 0)
    common = value * (389379338./389379660. if label=='CH' else 1.)
    return (int(calls or 0)>0 and int(r.get('constant_points') or 0)==24 and
            str(r.get('constant_max_relative','')) != '' and
            0 <= float(r['constant_max_relative']) <= 1.e-12 and
            0 < expected < math.inf and all(math.isclose(expected,v,rel_tol=1.e-12)
                for v in (common,float(r['madloop_8_pb']),float(r['madloop_16_pb']))))


def rates(d, r, left, right, finite=False):
    for source,label in ((left,'CH'), (right,'ME')):
        val = r.get(source+'_pb')
        if not val:
            continue
        d[label+'_pb'] = val
        err = r.get(source+'_error_pb')
        if not err:
            err = r[('ch' if label=='CH' else 'me')+'_error_pb']
        calls=r.get(source+'_calls') or r.get(label.lower()+'_calls')
        if finite and float(err)==0:
            check(constant_survey(r,label,float(val),calls),'Unverified zero host uncertainty')
            for key in ('constant_pb','constant_points','constant_max_relative'):
                d[key]=r[key]
        else:
            check(isfinite(float(val)) and 0 < float(err) < math.inf, 'Invalid host estimate')
        d[label+'_error_pb'] = err
        if calls:
            d[label+'_calls']=int(calls)
    for col in ('native_pb','native_error_pb','madloop_16_pb','confirm_pb','confirm_error_pb'):
        if r.get(col):
            check(isfinite(float(r[col])), 'Invalid reference estimate')
            d[col] = r[col]


def primary_surveys(d, row):
    """Keep both native draws, including a requested confirmation still in progress."""
    for field in ('host_job','madloop_job','madevent_job','confirm_job'):
        if row.get(field):
            d[field] = row[field]
    pulls = ('ch_vs_confirm','me_vs_confirm','confirm_vs_ml')
    for field in ('ch_vs_native','me_vs_native','native_vs_ml',*pulls):
        if row.get(field) not in (None,''):
            check(isfinite(float(row[field])), 'Invalid finite survey pull')
            d[field] = row[field]
    if row.get('confirm_calls') not in (None,''):
        d['confirm_calls'] = int(row['confirm_calls'])
    confirmation = ('confirm_job','confirm_calls','confirm_pb','confirm_error_pb',*pulls)
    if row['status'] != 'PASS' or not any(k in d for k in confirmation):
        return
    check(d.get('confirm_job') and d.get('confirm_calls',0)>0 and
          all(k in d for k in ('CH_pb','ME_pb','madloop_16_pb')) and
          float(d.get('confirm_pb',0))>0 and
          0<float(d.get('confirm_error_pb',0))<float(d['madloop_16_pb']),
          'Incomplete native confirmation')
    # The primary audit uses the raw CalcHEP units for the survey pair.
    value, error = float(d['confirm_pb']), float(d['confirm_error_pb'])
    expected = [(float(d[h+'_pb'])-value)/math.hypot(float(d[h+'_error_pb']),error)
                for h in ('CH','ME')]
    expected.append((value-float(d['madloop_16_pb']))/error)
    for field, pull in zip(pulls, expected):
        check(abs(pull)<=4 and (field not in d or
              math.isclose(float(d[field]),pull,rel_tol=1e-9,abs_tol=1e-10)),
              'Inconsistent native confirmation pull')


def add_finite(items, rows, extra=False):
    for r in rows:
        d = items[identity(r['process'])]
        check(d['category'] in (('other crossing',) if extra else ('zero','finite')),
              'Not a finite reaction '+r['process'])
        check(not d.get('finite_report'), 'Duplicate finite comparison')
        d['finite_report'] = 'crossed' if extra else 'primary'
        mark = r['status']
        d['notes'] = mark
        if r.get('raw_status'):
            d.update(raw_status=r['raw_status'],raw_max_point_relative=r.get('raw_max_point_relative',''),
                     replay_host_difference=r.get('max_host_change',''))
        if mark=='ZERO_CHECK':
            check(d['family'] in NULLS, 'Unexpected zero')
            if extra:
                limits = ('max_spinas','max_canonical','max_inverse','max_inverse_spin')
                check(all(0<=float(r[k])<=2e-30 for k in limits), 'Nonzero inverse')
                d['notes'] = 'Canonical SPINAS and direct inverse MadLoop null grids'
            else:
                check(0<=float(r['max_square_diff'])<=4e-30, 'Nonzero residual')
            d.update(point='compared', integrated='inapplicable', reference='MadLoop zero')
            continue
        check(d['integrated']=='pending', 'Duplicate finite comparison')
        rates(d,r,*(['ch','me'] if extra else ['n_calchep','madevent']),finite=True)
        error = r.get('max_point_relative' if extra else 'max_relative_diff')
        if error:
            d['max_point_relative']=error
            d['point'] = 'compared' if 0<=float(error)<=1e-7 and 'POINT_REVIEW' not in mark else 'review'
        if r.get('native_calls'):
            d['native_calls']=int(r['native_calls'])
        if 'native_pb' in d:
            d['reference']='MG5 loop squared'
        elif 'madloop_16_pb' in d and weight(d['family'].split())!='loop squared':
            d['reference']='MadLoop quadrature'
        if not extra:
            primary_surveys(d,r)
        if mark=='PASS':
            check(d['family'] not in NULLS, 'Expected a null grid')
            # A loop-induced rate also needs a direct event integration.
            if weight(d['family'].split())=='loop squared':
                check('native_pb' in d and float(d.get('native_error_pb',0))>0 and
                      int(r['native_calls'])>0, 'Missing loop-induced MG5 integration')
            check(all(k in d for k in ('CH_pb','ME_pb','madloop_16_pb')) and d['point']=='compared',
                  'Incomplete finite pass')
            # A small pull says little when the independent survey cannot
            # even resolve the entire cross section from the angular grid.
            if weight(d['family'].split())=='loop squared' and not (
                    0 < float(d['native_error_pb']) < float(d['madloop_16_pb'])):
                d.update(integrated='review', notes='NATIVE_REVIEW', original_mark=mark)
                continue
            d['integrated']='compared'
        elif 'REVIEW' in mark:
            d['integrated']='review'


def checked_replay(d, row):
    # The point test and the integrations are separate evidence. Reusing the
    # latter requires a match to the exact independently audited grid.
    path = Path(row['reference_grid'])
    for kind in ('precision_beam','precision','beam','null'):
        prefix = 'probe_'+kind+'_'
        if d.get(prefix+'status') != 'REPLAY_AGREES' or prefix+'index' not in d:
            continue
        if path.parts[-3:] != (d[prefix+'job'], d[prefix+'index'], 'points.tsv'):
            continue
        check(all(math.isclose(float(row['max_'+part]), d[prefix+part], rel_tol=1e-10)
                  for part in ('single','double')) and
              abs(float(row['max_point_relative'])-d[prefix+'error']) <= 1.1e-10,
              'Unmatched replay residuals')
        return kind
    raise ValueError('No matching independent beam or precision replay')


def verify_quadruple_grids(folder, row, *, fixed_legs=None):
    """Check the arithmetic used for every native call, including initialization."""
    grids = table(folder/'madloop_status.tsv')
    check(grids and len({g['grid'] for g in grids}) == len(grids), 'Missing or duplicate grids')
    fields = ('stability_unknown', 'stable', 'rescued', 'exceptional')
    for k in (*fields, 'madloop_calls', 'samples', 'iterations'):
        check(sum(int(g[k]) for g in grids) == int(row[k]), 'Changed survey counters')
    expected = {g['grid']: g for g in grids}
    def verify(grid, data):
        check(grid in expected, 'Unexpected or repeated MadLoop grid')
        g = expected.pop(grid)
        def counts(tag):
            match = re.findall(r'<'+tag+'>(.*?)</'+tag+'>', data, re.S)
            check(len(match) == 1, 'Missing or ambiguous MadLoop counters')
            values = [int(x) for x in match[0].split(',')]
            check(min(values) >= 0, 'Negative MadLoop counter')
            return values
        t, h = counts('t_return_code'), counts('h_return_code')
        n = counts('n_evals')[0]
        # The tens digit gives precision. The units digit identifies the
        # reduction library and does not count all fixed-precision calls.
        survey = data.splitlines()[0].split()
        check(len(survey) >= 6 and int(survey[3]) == int(g['samples']) > 0 and
              int(survey[5]) == int(g['iterations']) >= 3 and len(t) >= 5 and
              n == int(g['madloop_calls']) == sum(h) == sum(t) == t[2]+t[4] > 0 and
              h[1:5] == [int(g[k]) for k in fields] and h[4] == 0,
              'Unverified native quadruple-precision calls')
    cards = []
    root = folder/'process/SubProcesses'
    if root.is_dir():
        for f in root.glob('P*/G*/results.dat'):
            verify(str(f.parent.relative_to(root)), f.read_text())
    else:
        # The standalone driver archives native/. A complete export puts
        # it under project/integration beside a separate host MadEvent run.
        source = folder/'log.tgz'
        if not source.is_file() and folder.name == 'native':
            source = folder.parent/'log.tgz'
        check(source.is_file(), 'Missing native grid archive')
        prefixes = set()
        with tarfile.open(source) as archive:
            for member in archive:
                if not member.isfile():
                    continue
                parts = Path(member.name).parts
                if parts[-3:] == ('process','Source','run_card.inc'):
                    # Only cards in the same project as the native grids count.
                    if fixed_legs is not None:
                        prefixes.add(parts[:-3])
                        cards.append(archive.extractfile(member).read().decode())
                if (len(parts) >= 5 and parts[-5:-3] == ('process','SubProcesses')
                        and parts[-1]=='results.dat' and parts[-3].startswith('P')
                        and parts[-2].startswith('G')):
                    prefixes.add(parts[:-5])
                    verify('/'.join(parts[-3:-1]), archive.extractfile(member).read().decode())
            check(len(prefixes) <= 1 and len(cards) <= 1, 'Ambiguous native grid archive')
            if prefixes and source.parent != folder:
                # The parent archive also contains the host's rates. Tie
                # the selected native project to the compact copies.
                prefix, = prefixes
                for name in ('inputs.json','rates.tsv','madloop_status.tsv'):
                    copies = [m for m in archive if m.isfile() and Path(m.name).parts == prefix+(name,)]
                    check(len(copies)==1 and archive.extractfile(copies[0]).read()==(folder/name).read_bytes(),
                          'Mismatched native archive '+name)
    check(not expected, 'Missing native grid results')
    if fixed_legs is not None:
        from native_mg import verify_fixed_beams
        for path in (folder/'run_card.inc', folder/'process/Source/run_card.inc'):
            if path.is_file():
                cards.append(path.read_text())
        check(cards, 'Missing compiled beam card')
        check(len(set(cards))==1, 'Conflicting compiled beam cards')
        verify_fixed_beams(cards[0], fixed_legs)


def native_survey_inputs(row, mode):
    """Tie a stock native measurement to its process, seed and precision."""
    check(row['method']=='MG5_aMC_stock', 'Expected a stock native survey')
    folder = Path(row['native_dir'])
    data = json.loads((folder/'inputs.json').read_text())
    card = data['run_card']
    check(card.pop('CTModeRun') == mode == int(row['reduction']) and
          data['seed'] == card['iseed'] == int(row['seed']) and
          card['survey_randinit'] == int(row['randinit']) and
          data['legs'] == row['process'].replace(' -> ',' ').split(),
          'Wrong native precision, process or seed')
    rate, = table(folder/'rates.tsv')
    check(rate['host']=='MG5_aMC' and rate['process']==row['process'] and
          float(rate['value_pb']) == float(row['native_pb']) and
          float(rate['error_pb']) == float(row['native_error_pb']) and
          int(rate['calls']) == int(row['native_calls']), 'Changed native measurement')
    return data


def verify_fixed_survey(row):
    """Require original evidence even when there was no usable earlier rate."""
    data = native_survey_inputs(row, 4)
    verify_quadruple_grids(Path(row['native_dir']), row, fixed_legs=data['legs'])
    return data


def check_native_precision(old, new, *, fixed_beams=False):
    """Verify a precision change or a second fixed-precision survey with fixed beams."""
    def same_location(key):
        a,b = old[key],new[key]
        return a == b or (Path(a).exists() and Path(b).exists() and Path(a).samefile(b))
    same = ('process','method','host_seed','seed','randinit',
            'max_point_relative','max_single','max_double','madloop_8_pb','madloop_16_pb',
            'ch_calls','ch_pb','ch_error_pb','me_calls','me_pb','me_error_pb')
    check(old['status']=='RATE_REVIEW' and old['method']=='MG5_aMC_stock' and
          all(old[k] == new[k] for k in same) and same_location('host_dir') and
          same_location('reference_grid'), 'Changed hosts, reference grid or seeds')
    inputs = [native_survey_inputs(old, 4 if fixed_beams else -1),
              verify_fixed_survey(new) if fixed_beams else native_survey_inputs(new, 4)]
    check(inputs[0] == inputs[1], 'Changed native physics or survey settings')
    if fixed_beams:
        check(not Path(new['native_dir']).samefile(old['native_dir']), 'Expected a fresh fixed-beam run')
        verify_quadruple_grids(Path(old['native_dir']), old)
    else:
        verify_quadruple_grids(Path(new['native_dir']), new)


def add_supplement(items, rows, precision=None, fixed_beams=None):
    """Keep the unavailable original survey and the independent retry distinct."""
    check(len(rows) == 1, 'Expected one audited finite survey')
    r = rows[0]
    d = items[identity(r['process'])]
    flags=set(d['notes'].split(','))
    replay = ('POINT_REVIEW' in flags and d.get('finite_report')=='crossed' and
              flags <= {'POINT_REVIEW','GRID_REVIEW','RATE_REVIEW','UNSTABLE',
                        'SINGLE_POLE_REVIEW','DOUBLE_POLE_REVIEW'})
    check(d.get('finite_report') in ('primary', 'crossed') and
          d['family'] not in NULLS and weight(d['family'].split()) == 'loop squared' and
          d['integrated'] in ('pending', 'review') and
          (replay or (d['point'] in ('pending','compared') and d['notes'] in ('NATIVE_MISSING', 'INCOMPLETE', 'HOST_MISSING,NATIVE_MISSING',
                         'NATIVE_REVIEW', 'HOST_MISSING,NATIVE_REVIEW', 'RATE_REVIEW', 'HOST_MISSING'))) and
          'supplement_method' not in d, 'Not an outstanding loop-induced survey')
    check(r['method'] in ('MG5_aMC_full_weight', 'MG5_aMC_stock') and
          0 < int(r['seed']) <= 30080 and int(r['host_seed']) != int(r['seed']),
          'Unexpected reference method or seed')
    if replay and r['status'] in ('RATE_REVIEW', 'SUPPLEMENT_AGREES'):
        kind = checked_replay(d, r)
        check(0 <= float(r['max_point_relative']) <= 1e-7 and
              0 < float(r['madloop_16_pb']) < math.inf, 'Invalid replay grid')
        for prefix, name in (('native','native'),('CH','ch'),('ME','me')):
            check(all(float(d[prefix+k]) == float(r[name+k])
                      for k in ('_pb','_error_pb','_calls')),
                  'Point replay cannot replace integrated samples')
        d.update(original_max_point_relative=d['max_point_relative'],
                 original_madloop_16_pb=d['madloop_16_pb'],
                 point_resolution=kind.replace('_',' ')+' replay with original integrals',
                 point='compared', max_point_relative=r['max_point_relative'],
                 madloop_16_pb=r['madloop_16_pb'])
    if precision is not None:
        check(replay and len(precision)==1 and r['status']=='RATE_REVIEW',
              'Expected a failed survey with a verified point replay')
        check_native_precision(r, precision[0])
        d.update(automatic_native=r['native_dir'], automatic_status=r['status'],
                 automatic_native_pull=r['native_pull'], automatic_CH_pull=r['ch_native_pull'],
                 automatic_ME_pull=r['me_native_pull'], native_precision='quadruple',
                 native_precision_calls=precision[0]['madloop_calls'],
                 native_precision_pb=precision[0]['native_pb'],
                 native_precision_error_pb=precision[0]['native_error_pb'],
                 native_precision_pull=precision[0]['native_pull'])
        r = precision[0]
    if fixed_beams is not None:
        check(len(fixed_beams)==1, 'Expected one fixed-beam replay')
        check_native_precision(r, fixed_beams[0], fixed_beams=True)
        d.update(before_beam_native=r['native_dir'], before_beam_status=r['status'],
                 before_beam_pb=r['native_pb'], before_beam_error_pb=r['native_error_pb'],
                 before_beam_pull=r['native_pull'], fixed_beam_card='verified')
        r = fixed_beams[0]
    if r['method'] == 'MG5_aMC_full_weight':
        check(all(int(r[k]) > 0 for k in ('config','amplitudes','flows','spins','divisor')) and
              int(r['samples']) == int(r['native_calls']), 'Missing full-weight data')
    d.update(supplement_method=r['method'], supplement_status=r['status'],
             supplement_grid=r.get('reference_grid',''),
             supplement_native=r['native_dir'], supplement_seed=r['seed'],
             supplement_pole_warnings=r.get('pole_warnings_printed',''))
    if r['status'] != 'SUPPLEMENT_AGREES':
        d['integrated'] = 'review'
        if 'POINT_REVIEW' in r['status']:
            d['point'] = 'review'
        return
    check(0 <= float(r['max_point_relative']) <= 1e-7 and
          int(r['exceptional']) == 0 and int(r['iterations']) >= 3 and
          int(r['madloop_calls']) > 0 and
          int(r['madloop_calls']) == sum(int(r[k]) for k in ('stable','rescued','stability_unknown')),
          'Invalid stability or point check')
    fine = float(r['madloop_16_pb'])
    check(isfinite(fine) and fine > 0, 'Invalid angular reference')
    native, uncertainty = float(r['native_pb']), float(r['native_error_pb'])
    check(0 < uncertainty < fine, 'Unresolved native statistical error')
    if 'madloop_16_pb' in d:
        check(math.isclose(float(d['madloop_16_pb']), fine, rel_tol=1e-9),
              'Changed angular reference')
    if 'native_pb' in d:
        if not replay and 'REVIEW' in d['notes']:
            check((native, uncertainty) != (float(d['native_pb']),float(d['native_error_pb'])),
                  'Unchanged flagged native estimate')
        for field in ('native_pb','native_error_pb','native_calls'):
            if field in d:
                d['original_'+field] = d[field]
    for name, prefix in (('native','native'), ('ch','CH'), ('me','ME')):
        value, error = float(r[name+'_pb']), float(r[name+'_error_pb'])
        constant=(name!='native' and error==0 and constant_survey(r,prefix,value,r[name+'_calls']))
        check(isfinite(value) and value > 0 and int(r[name+'_calls']) > 0 and
              (constant or (0 < error < math.inf and abs(fine - float(r['madloop_8_pb'])) <= error)),
              'Invalid finite survey or unconverged grid')
        for suffix, v in (('_pb', value), ('_error_pb', error)):
            check(name=='native' or prefix+suffix not in d or
                  math.isclose(float(d[prefix+suffix]), v, rel_tol=1e-12),
                  'Repeat changed the original host')
        scale = 389379338./389379660. if name == 'ch' else 1.
        tests = [] if constant else [('_pull', (scale*value-fine)/(scale*error))]
        if name != 'native':
            tests.append(('_native_pull', (scale*value-native)/math.hypot(scale*error, uncertainty)))
        for suffix, pull in tests:
            check(abs(pull) <= 4 and math.isclose(pull, float(r[name+suffix]),
                                                    rel_tol=1e-9, abs_tol=1e-10),
                  'Finite survey pull changed or exceeds tolerance')
        if name != 'native':
            d[prefix+'_pull'] = r[name+'_native_pull']
    rates(d,r,'ch','me',finite=True)
    d.update(point='compared', integrated='compared', reference='MG5 loop squared',
             native_calls=int(r['native_calls']), supplement_max_point=r['max_point_relative'],
             original_status=d['notes'], notes=r['status'])
    d.setdefault('max_point_relative',r['max_point_relative'])


def neutral_probes(items,rows):
    for r in rows:
        d=items[identity(r['process'])]
        check(d['category']=='other crossing' and 'neutral_job' not in d and
              ''.join(r['process'].replace(' -> ',' ').split())==r['index'] and
              set(r['index'])<=set('AZh'), 'Unexpected neutral grid')
        d['neutral_job']=r['host_job']
        if r['status']=='INCOMPLETE':
            continue
        error=float(r['max_point_relative'])
        check(0<=error<math.inf and int(r['points'])==24 and r['host_job'] and r['grid_job']
              and r['status']==('POINT_REVIEW' if error>1e-7 else 'POINTS_AGREE'),
              'Unverified neutral crossing grid')
        d.update(neutral_probe_error=error,neutral_probe_grid=r['grid_job'])
        if error>1e-7:
            d['point']='review'
        elif d['point']=='pending':
            d['point']='compared'


def induced_probes(items, rows):
    """An independent point grid cannot supply an event integration."""
    for r in rows:
        d=items[identity(r['process'])]
        check(d['category']=='other crossing' and weight(d['family'].split())=='loop squared'
              and d['family'] not in NULLS and 'probe_job' not in d,
              'Unexpected inverse grid')
        d.update(probe_job=r['job'],probe_status=r['status'],probe_process=r['process'],
                 probe_prior_point=d['point'])
        if r['status']=='INCOMPLETE':
            continue
        error=float(r['max_point_relative'])
        codes=[int(code) for code in r['stability_codes'].split(',')]
        check(int(r['points'])==24 and int(r['CTModeRun']) in (-1,4)
              and all(code>=0 and code//100%10!=4 for code in codes)
              and all(0<=float(r[key])<math.inf for key in
                      ('max_point_relative','max_single','max_double')),
              'Invalid direct grid')
        check(r['status']==('POINT_REVIEW' if error>1e-7 else 'POINTS_AGREE'),
              'Unverified direct comparison')
        d.update(probe_error=error,probe_points=24,probe_precision=r['CTModeRun'])
        if error>1e-7:
            d['point']='review'
        elif d['point']=='pending':
            d['point']='compared'


def induced_replay(items, rows, kind):
    """A separately audited replay can clarify a point flag, never an integral."""
    check(kind in ('null','beam','precision','precision_beam'),'Invalid induced replay')
    prefix='probe_'+kind+'_'
    for r in rows:
        d=items[identity(r['process'])]
        check(d.get('probe_process')==r['process'] and prefix+'job' not in d and r['job']
              and r['job']!=d['probe_job'],'Unmatched or duplicate point replay')
        if kind=='precision_beam':
            # The variant of the null shell must be paired to the actual
            # fixed-precision grid. Preserve both earlier discrepancies.
            check(d.get('probe_precision_status')=='POINT_REVIEW'
                  and int(d['probe_precision_mode'])==4
                  and r['job'] not in (d['probe_precision_job'], d.get('probe_beam_job')),
                  'A combined replay needs the unresolved fixed-precision grid')
            parent=d['probe_precision_job'],d['probe_precision_error'],4
        else:
            parent=d['probe_job'],d.get('probe_error'),d.get('probe_precision')
        d[prefix+'job']=r['job']
        d[prefix+'status']=r['status']
        if r['status']=='INCOMPLETE':
            continue
        check(d.get('probe_points')==24 and int(r['points'])==24
              and r['raw_job']==parent[0]
              and math.isclose(float(r['raw_max_point_relative']),parent[1],rel_tol=1.e-12)
              and int(r['raw_CTModeRun'])==int(parent[2]),
              'Wrong original grid for replay')
        pair=int(r['raw_CTModeRun']),int(r['CTModeRun'])
        check(pair==(-1,4) if kind=='precision' else pair[0]==pair[1],
              'Wrong precision for replay')
        codes=[int(code) for code in r['stability_codes'].split(',')]
        check(all(code>=0 and code//100%10!=4 for code in codes)
              and all(0<=float(r[k])<math.inf for k in
                      ('max_point_relative','max_single','max_double'))
              and 0<=float(r['max_host_change'])<=1.e-10,
              'Unverified replay grid or changed host')
        error=float(r['max_point_relative'])
        check(r['status']==('POINT_REVIEW' if error>1.e-7 else 'REPLAY_AGREES'),
              'Unverified replay comparison')
        if r.get('index') is not None:
            d[prefix+'index']=str(r['index'])
            d[prefix+'single']=float(r['max_single'])
            d[prefix+'double']=float(r['max_double'])
        d[prefix+'error']=error
        d[prefix+'mode']=r['CTModeRun']
        d[prefix+'host_change']=r['max_host_change']
        if error>1.e-7:
            d['point']='review'
        elif d['probe_prior_point']!='review':
            d['point']='compared'
            d['point_resolution']=kind.replace('_',' ')+' replay'


def add_fks(items, rows):
    for r in rows:
        d = items[identity(r['process'])]
        check(d['category'] in ('inclusive','radiation','other crossing') and not d['reference'],
              'Duplicate or unexpected MadFKS result')
        if d['category']=='inclusive' and any(t.lower() in tuple('udscbt') for t in r['process'].split()):
            check(r.get('corrections')=='QCD+QED','Need both inclusive correction orders')
        d.update(reference='MadFKS', notes=r.get('notes',''), integrated=r['status'],
                 corrections=r.get('corrections',''))
        rates(d,r,'n_calchep','MadEvent')
        if r['status']=='review' and all(k in d for k in ('CH_pb','ME_pb','native_pb','native_error_pb')):
            check(float(d['native_error_pb'])>0, 'Invalid original MadFKS precision')
            for h in ('CH','ME'):
                d[h+'_pull'] = ((float(d[h+'_pb'])-float(d['native_pb'])) /
                                math.hypot(float(d[h+'_error_pb']),float(d['native_error_pb'])))
        if r['status']=='compared':
            check(all(k in d for k in ('CH_pb','ME_pb','native_pb','native_error_pb')) and
                  float(d['native_error_pb'])>0,
                  'Missing estimate for '+r['process'])
            for host,label in [('n_calchep','CH'), ('MadEvent','ME')]:
                check(int(r[host+'_calls'])>0, 'No host calls')
                delta = float(d[label+'_pb']) - float(d['native_pb'])
                sigma = math.hypot(float(d[label+'_error_pb']), float(d['native_error_pb']))
                d[label+'_pull'] = delta/sigma
                check(abs(delta/sigma)<=3 and math.isclose(delta/sigma,float(r[host+'_pull']),
                      rel_tol=1e-9,abs_tol=1e-10), 'Review '+r['process'])


def repeat_interference(items, rows):
    for row in rows:
        if row['status']!='PASS':
            continue
        k=identity(row['process'])
        d=items[k]
        check(d['reference']=='MadLoop quadrature' and d['point']=='compared' and
              d['integrated']=='review' and d['notes']=='RATE_REVIEW',
              'Need a finite interference rate with an initial survey discrepancy')
        new={k:dict(category=d['category'],family=d['family'],point='pending',integrated='pending')}
        add_finite(new,[row],extra=True)
        r=new[k]
        check(float(d['madloop_16_pb'])==float(r['madloop_16_pb']) and
              max(abs(float(row[p])) for p in ('ch_common_pull','me_pull'))<=4,
              'Different reference or inconsistent repeat')
        for host in ('CH','ME'):
            check(r[host+'_calls']>d[host+'_calls'] and
                  float(r[host+'_error_pb'])<float(d[host+'_error_pb']),'Need improved precision')
        for host in ('CH','ME'):
            for field in ('_calls','_pb','_error_pb'):
                d[host+'_repeat'+field]=r[host+field]
        d.update(integrated='compared',notes='Initial rate flagged. Higher statistics agree.')


def review_repeat(items, rows, native=False):
    # Retain the survey draw. A more precise follow-up can only address
    # an integration outlier, never a point mismatch or a missing sample.
    for r in rows:
        d=items[identity(r['process'])]
        if r['status'] not in ('compared','FOLLOWUP_AGREES'):
            continue
        if native:
            check(d['notes']=='RATE_REVIEW' and r['initial_status']=='RATE_REVIEW'
                  and d['reference']=='MG5 loop squared' and
                  int(r['follow_calls'])>d['native_calls'] and
                  float(d['native_pb'])==float(r['initial_pb']) and
                  float(d['native_error_pb'])==float(r['initial_error_pb']) and
                  0<float(r['follow_error_pb'])<float(r['initial_error_pb']),
                  'Different initial or repeat survey')
            value, error = float(r['follow_pb']), float(r['follow_error_pb'])
            grid = float(d['madloop_16_pb'])
            check(error < grid and grid==float(r['madloop_16_pb']) and
                  int(r['initial_calls'])==d['native_calls'],
                  'Different quadrature or initial survey')
            pulls = {'follow_pull': (value-grid)/error}
            for host in ('CH','ME'):
                pulls[host.lower()+'_pull'] = ((float(d[host+'_pb'])-value)/
                                              math.hypot(error,float(d[host+'_error_pb'])))
            check(all(abs(x)<=4 and math.isclose(x,float(r[k]),rel_tol=1e-9,abs_tol=1e-10)
                      for k,x in pulls.items()), 'Inconsistent native confirmation')
            d.update(confirm_pb=r['follow_pb'],confirm_error_pb=r['follow_error_pb'],
                     confirm_calls=r['follow_calls'])
        else:
            check(d['reference']=='MadFKS' and d['integrated']=='review' and
                  all(float(d[k])==float(r[k]) for k in ('native_pb','native_error_pb')),
                  'Different MadFKS estimate')
            follow={identity(r['process']):dict(category=d['category'],reference='')}
            add_fks(follow,[r])
            values=next(iter(follow.values()))
            for host in ('CH','ME'):
                check(values[host+'_calls']>d[host+'_calls'], 'Insufficient repeat statistics')
                for k in ('_pb','_error_pb','_pull','_calls'):
                    d[host+'_repeat'+k]=values[host+k]
        check(d['point']=='compared' and d['integrated']=='review','Missing original review')
        d.update(integrated='compared',notes='Initial rate flagged. Higher statistics agree.')


ORDER_FIELDS = ('index','born','angular_exponent','soft_pass')


def madfks_survey(d, name, summary, orders, seeds):
    """Rebuild the signed sum and both pulls from the audited correction orders."""
    key = identity(name)
    factor = float(summary['spin_factor'])
    parts = {o['order']:o for o in orders}
    check(summary['process']==name and not summary.get('notes') and
          summary['status'] in ('review','compared') and
          len(orders)==len(parts) and '+'.join(sorted(parts))==summary['corrections']
          ==d['corrections'] and sum(o['born']=='True' for o in orders)==1,
          'Missing, duplicate or mismatched correction order')
    for o in orders:
        seed = int(o['seed'])
        check(o['process']==name and o['born'] in ('True','False') and
              seed > 0 and seed not in seeds and int(o['iterations'])==4 and
              int(o['points'])>0 and int(o['grid'])>0 and int(o['pole_pass'])==20 and
              int(o['soft_pass'])>0 and 0<=int(o['mint_rejected'])<2 and
              int(o['exceptional'])==0 and int(o['madloop_calls'])>0 and
              0<=int(o['rescued'])<=int(o['madloop_calls']) and
              isfinite(float(o['signed_pb'])) and 0<float(o['error_pb'])<math.inf,
              'Unverified MadFKS contribution or repeated random seed')
        seeds.add(seed)
    value = factor*math.fsum(float(o['signed_pb']) for o in orders)
    error = factor*math.hypot(*(float(o['error_pb']) for o in orders))
    check(0<factor<math.inf and math.isclose(value,float(summary['native_pb']),rel_tol=1e-13)
          and math.isclose(error,float(summary['native_error_pb']),rel_tol=1e-13),
          'Inconsistent signed MadFKS sum')
    row = dict(category=d['category'],reference='')
    add_fks({key:row},[summary])
    # Audit the supplied pulls even when a comparison was flagged.
    for source,h in [('n_calchep','CH'),('MadEvent','ME')]:
        pull = (float(row[h+'_pb'])-value)/math.hypot(float(row[h+'_error_pb']),error)
        check(math.isclose(pull,float(summary[source+'_pull']),rel_tol=1e-9,abs_tol=1e-10),
              'Inconsistent host pull')
        row[h+'_pull'] = pull
    check((max(abs(row[h+'_pull']) for h in ('CH','ME'))<=3)==(summary['status']=='compared'),
          'Incorrect comparison status')
    return parts,row


def confirm_madfks(items, first_summary, first_orders, second_summary, second_orders):
    """Check a second native integration against the same two repeated host surveys."""
    name = first_summary['process']
    key = identity(name)
    d = items[key]
    check(d['reference']=='MadFKS' and d['integrated']=='review' and d['point']=='compared'
          and 'confirm_pb' not in d,
          'Expected a flagged rate with a verified point')
    check(first_summary['spin_factor']==second_summary['spin_factor']
          and all(float(d[k])==float(first_summary[k]) for k in ('native_pb','native_error_pb')),
          'Changed spin factor or original MadFKS rate')
    seeds = set()
    original,before = madfks_survey(d,name,first_summary,first_orders,seeds)
    repeat,after = madfks_survey(d,name,second_summary,second_orders,seeds)
    check(original.keys()==repeat.keys() and
          0<float(after['native_error_pb'])<float(before['native_error_pb']),
          'Missing orders or no improvement in native precision')
    changes = {}
    for order,old in original.items():
        new = repeat[order]
        check(all(old[k]==new[k] for k in ORDER_FIELDS)
              and int(new['points'])>int(old['points']) and int(new['grid'])>=int(old['grid']),
              'Changed native integration or insufficient statistics')
        changes['confirm_'+order+'_shift'] = ((float(new['signed_pb'])-float(old['signed_pb'])) /
                                             math.hypot(float(new['error_pb']),float(old['error_pb'])))
    for h in ('CH','ME'):
        check(before[h+'_calls']>d[h+'_calls'] and
              all(float(before[h+k])==float(after[h+k]) for k in ('_pb','_error_pb','_calls')),
              'Need the same higher-statistics host runs for both native comparisons')
        for k in ('_pb','_error_pb','_calls','_pull'):
            changes[h+'_repeat'+k] = before[h+k]
        changes[h+'_confirm_pull'] = after[h+'_pull']
        changes[h+'_original_confirm_pull'] = ((float(d[h+'_pb'])-float(after['native_pb'])) /
                                              math.hypot(float(d[h+'_error_pb']),float(after['native_error_pb'])))
    d.update(changes, confirm_pb=after['native_pb'], confirm_error_pb=after['native_error_pb'],
             initial_seeds=','.join(original[k]['seed'] for k in sorted(original)),
             confirm_spin_factor=second_summary['spin_factor'],
             confirm_settings=json.dumps({key:[r[k] for k in ORDER_FIELDS+('points','grid')]
                                          for key,r in repeat.items()},sort_keys=True),
             confirm_seeds=','.join(repeat[k]['seed'] for k in sorted(repeat)),
             confirm_points=sum(int(o['points']) for o in second_orders),
             integrated=second_summary['status'],
             notes='Both host and native surveys repeated. See the original and confirmation pulls.')


def madfks_reports(folder):
    rows = table(folder/'comparison.tsv')
    by_name = {r['process']:r for r in rows}
    check(len(rows)==len(by_name),'Duplicate MadFKS process')
    parts = {}
    for o in table(folder/'orders.tsv'):
        parts.setdefault(o['process'],[]).append(o)
    return by_name,parts


def madfks_confirmations(items, first, second):
    """Both folders must come from the sector reporter, each with its own native work tree."""
    old,initial = madfks_reports(first)
    new,follow = madfks_reports(second)
    check(follow and set(follow)=={k for k,v in new.items() if v['status'] in ('review','compared')},
          'Need a complete independent MadFKS report for every repeated order')
    for name,orders in follow.items():
        check(name in old and name in initial,'No matching original native survey')
        confirm_madfks(items,old[name],initial[name],new[name],orders)


def replica_host(folder, name):
    """Read both surveys from one unmodified public export."""
    data = json.loads((folder/'inputs.json').read_text())
    check(data['legs']==name.replace(' -> ',' ').split() and data['status']=='available'
          and data['incoming_count']==2 and data['sampling']=='signed smooth',
          'Wrong exported reaction or sampling')
    records = table(folder/'rates.tsv')
    check_signed_components(folder,data,records)
    # The spin projections are summed in a fixed order. The worker count
    # may change between independent runs, never in a resumed survey.
    count = None
    if 'spin_workers' in data:
        count = data.pop('spin_workers')
        check(data.get('provider')=='charged_boson' and type(count) is int and 1<=count<=81,
              'Invalid spin worker count')
    seed = data.pop('seed')
    check(type(seed) is int and 1<=seed<=30080, 'Invalid survey seed')
    settings = tuple(data.pop(k) for k in ('points','iterations','radiation_samples'))
    check(all(type(x) is int and x>0 for x in settings), 'Invalid survey settings')
    rates = {}
    hosts = {'n_calchep':'CH', 'MadEvent':'ME'}
    for row in records:
        h = hosts.get(row['host'])
        check(row['process']==name and h and h not in rates, 'Unexpected or duplicate host')
        val,err,calls = float(row['value_pb']),float(row['error_pb']),int(row['calls'])
        check(isfinite(val) and 0<err<math.inf and calls>0, 'Invalid host result')
        rates[h] = (val,err,calls)
    check(len(rates)==2, 'Need both public integrations')
    return data,seed,settings,rates,count


def verify_host_pair(d, initial, repeat):
    """Bind a confirmation to distinct public surveys of the same observable."""
    check((initial[4] is None)==(repeat[4] is None),'Inconsistent spin worker metadata')
    check(initial[0]==repeat[0] and initial[1]%15040!=repeat[1]%15040,
          'Changed observable or reused host seed')
    check(math.prod(repeat[2][:2])>math.prod(initial[2][:2]) and repeat[2][2]>=initial[2][2],
          'Insufficient host sampling')
    for host,rate in initial[3].items():
        check(repeat[3][host][2]>rate[2], 'Insufficient host calls')
        for prefix,observed in (('',rate),('_repeat',repeat[3][host])):
            expected = tuple(float(d[host+prefix+k]) for k in ('_pb','_error_pb','_calls'))
            check(observed==expected, 'Export does not match recorded host history')


def confirmation_hosts(items, pairs):
    """When raw exports are supplied, require a pair for every native confirmation."""
    remaining = {k for k,d in items.items() if 'confirm_spin_factor' in d}
    checked = {}
    for original,larger in pairs:
        legs = json.loads((original/'inputs.json').read_text())['legs']
        name = ' '.join(reaction(legs))
        k = identity(name)
        check(k in remaining, 'Unexpected or repeated confirmation host pair')
        initial,repeat = (replica_host(folder,name) for folder in (original,larger))
        verify_host_pair(items[k],initial,repeat)
        checked[k] = dict(confirm_host_seeds=f'{initial[1]},{repeat[1]}')
        if initial[4] is not None:
            checked[k]['confirm_spin_workers'] = f'{initial[4]},{repeat[4]}'
        remaining.remove(k)
    check(not remaining, 'Missing public surveys for a native confirmation')
    for k,metadata in checked.items():
        items[k].update(metadata)


def madfks_replicas(items, filename):
    """Audit a fixed collection of equal-statistics native runs against two host pairs."""
    plan = json.loads(filename.read_text())
    name = plan['process']
    d = items[identity(name)]
    check(d['point']=='compared' and d['reference']=='MadFKS' and d['integrated']=='review'
          and 'confirm_pb' in d and 'ensemble_pb' not in d, 'Need an unresolved native repeat')
    root = filename.parent
    initial,repeat,fresh = [replica_host(root/path,name) for path in plan['hosts']]
    verify_host_pair(d,initial,repeat)
    if 'confirm_host_seeds' in d:
        check(d['confirm_host_seeds']==f'{initial[1]},{repeat[1]}', 'Different confirmation exports')
    # The second sign uses a stream displaced by half the seed range.
    check((repeat[4] is None)==(fresh[4] is None),'Inconsistent spin worker metadata')
    check(repeat[0]==fresh[0] and fresh[1]%15040 not in (initial[1]%15040,repeat[1]%15040),
          'Changed observable or reused host seed')
    check(math.prod(fresh[2][:2])>math.prod(repeat[2][:2]) and fresh[2][2]>=repeat[2][2]
          and all(fresh[3][h][2]>rate[2] for h,rate in repeat[3].items()),
          'Insufficient host sampling')

    # Require the complete planned list before examining any of the estimates.
    a,b = [root/path for path in plan['reports']]
    runs = [str(entry['run']) for entry in plan['replicas']]
    n = len(runs)
    check(n>=2 and len(set(runs))==n and all(s.isdigit() for s in runs)
          and all({p.name for p in base.iterdir() if p.is_dir() and p.name.isdigit()}==set(runs)
                  for base in (a,b)), 'Incomplete or duplicate replica set')
    specs = json.loads(d['confirm_settings'])
    seeds = set(map(int,(d['initial_seeds']+','+d['confirm_seeds']).split(',')))
    values,errors,details = [],[],[]
    for run,entry in zip(runs,plan['replicas']):
        first,first_orders = madfks_reports(a/run)
        last,last_orders = madfks_reports(b/run)
        check(first_orders==last_orders and set(first_orders)=={name},
              'Different native replica used for the two host pairs')
        orders = first_orders[name]
        check(set(entry['seeds'])==set(specs)=={o['order'] for o in orders},
              'Missing declared correction order')
        for o in orders:
            order = o['order']
            check(o['run']==run and int(o['seed'])==entry['seeds'][order] and
                  (int(o['points']),int(o['grid']))==(plan['points'],plan['grid'])
                  and [o[k] for k in ORDER_FIELDS]==specs[order][:len(ORDER_FIELDS)]
                  and plan['points']>int(specs[order][-2]) and plan['grid']>=int(specs[order][-1]),
                  'Replica does not match the planned calculation')
        pulls = []
        for summary,export,used in ((first[name],repeat,seeds),(last[name],fresh,set())):
            check(summary['spin_factor']==d['confirm_spin_factor'], 'Changed spin average')
            _,row = madfks_survey(d,name,summary,orders,used)
            pulls.append({h:row[h+'_pull'] for h in ('CH','ME')})
            for h,rate in export[3].items():
                check(rate==tuple(float(row[h+k]) for k in ('_pb','_error_pb','_calls')),
                      'Report does not match the exported host files')
        values.append(float(row['native_pb']))
        errors.append(float(row['native_error_pb']))
        details.append(dict(run=run,orders={o['order']:[o['seed'],o['signed_pb'],o['error_pb']]
                                           for o in orders},pb=values[-1],error_pb=errors[-1],pulls=pulls))

    # Each native draw is counted once. The observed scatter never widens the test.
    value = math.fsum(values)/n
    error = math.hypot(*errors)/n
    scatter = math.sqrt(math.fsum((v-value)**2 for v in values)/(n*(n-1)))
    check(0<error<float(d['confirm_error_pb']), 'No gain in native precision')
    spread = max(abs(values[i]-values[j])/math.hypot(errors[i],errors[j])
                 for i,j in combinations(range(n),2))
    data = dict(ensemble_pb=value,ensemble_error_pb=error,ensemble_scatter_pb=scatter,
                ensemble_max_pair_pull=spread,ensemble_runs=json.dumps(details,separators=(',',':')),
                ensemble_host_seeds=','.join(str(host[1]) for host in (initial,repeat,fresh)))
    # The same total can hide opposite shifts in the separate orders.
    # Keep these diagnostics distinct from the prespecified total-rate test.
    for order in specs:
        parts = [tuple(map(float,r['orders'][order][1:])) for r in details]
        data['ensemble_'+order+'_max_pair_pull'] = max(
            abs(x-y)/math.hypot(ex,ey) for (x,ex),(y,ey) in combinations(parts,2))
    passed = spread<=3
    for h,(val,err,calls) in fresh[3].items():
        data[h+'_ensemble_pb'],data[h+'_ensemble_error_pb'],data[h+'_ensemble_calls'] = val,err,calls
        for suffix,export in [('_repeat_ensemble_pull',repeat),('_ensemble_pull',fresh)]:
            host,sigma,_ = export[3][h]
            pull = (host-value)/math.hypot(sigma,error)
            data[h+suffix] = pull
            passed &= abs(pull)<=3
    d.update(data, integrated='compared' if passed else 'review',
             notes='Independent native replicas and two host repeats. See all survey pulls.')


def finite_precision_repeat(items, rows):
    """Record a higher-statistics host check without silently replacing the survey."""
    check(len(rows)==1, 'Expected one host precision repeat')
    r=rows[0]
    d=items[identity(r['process'])]
    check(d['point']=='compared' and d['integrated']=='compared' and
          d['reference']=='MadLoop quadrature' and 'CH_repeat_pb' not in d,
          'Need one original finite interference comparison')
    ref=float(d['madloop_16_pb'])
    check(math.isclose(ref,float(r['madloop_16_pb']),rel_tol=1e-10) and
          abs(int(r['initial_seed'])-int(r['repeat_seed'])) not in (0,15040),
          'Wrong reference or overlapping random streams')
    worst=0.
    converged=True
    for host in ('CH','ME'):
        key=host.lower()
        for suffix in ('_pb','_error_pb'):
            check(math.isclose(float(d[host+suffix]),float(r['initial_'+key+suffix]),rel_tol=1e-12),
                  'Repeat changed original estimate')
        prior=int(r['initial_'+key+'_calls'])
        check(0<prior<int(r[key+'_calls']) and int(d.get(host+'_calls',prior))==prior,
              'Missing or unchanged sample count')
        error=float(r[key+'_error_pb'])
        check(0<error<math.inf, 'Invalid host error')
        scale=389379338./389379660. if host=='CH' else 1.
        pull=(scale*float(r[key+'_pb'])-ref)/(scale*error)
        check(isfinite(pull) and math.isclose(pull,float(r[key+'_pull']),rel_tol=1e-9,abs_tol=1e-10),
              'Incorrect pull on repeat')
        worst=max(worst,abs(pull))
        converged &= abs(float(r['madloop_8_pb'])-ref)<error
        d[host+'_calls']=prior
        for suffix in ('_pb','_error_pb','_calls','_pull'):
            d[host+'_repeat'+suffix]=r[key+suffix]
    d.update(precision_seed=r['repeat_seed'],precision_status=r['status'])
    if worst>4 or not converged or r['status']!='REPEAT_AGREES':
        d.update(integrated='review',notes='Review additional host survey')


def survey_precision(d):
    """Show how well resolved an agreement is without changing the pass criteria."""
    if d['integrated'] not in ('compared','review'):
        return
    ref = next((d[k] for k in ('ensemble_pb','confirm_pb','native_pb','madloop_16_pb')
                if d.get(k) not in (None,'')),None)
    if not ref or not float(ref):
        return
    scale = abs(float(ref))
    for term in ('CH','ME'):
        error = (d.get(term+'_ensemble_error_pb') or d.get(term+'_repeat_error_pb')
                 or d.get(term+'_error_pb'))
        if error:
            d[term+'_error_over_reference'] = float(error)/scale
    error = d.get('ensemble_error_pb') or d.get('confirm_error_pb') or d.get('native_error_pb')
    if error:
        d['native_error_over_reference'] = float(error)/scale


def complete_reaction(d):
    if d['category']=='color control' or d['point']!='compared':
        return False
    if d['family'] in NULLS:
        return d['integrated']=='inapplicable' and d['reference']=='MadLoop zero'
    return d['integrated']=='compared'


def family_summary(rows):
    """One primary reaction is sufficient for a family test, never for all its crossings."""
    groups = {}
    for d in rows:
        if d['category']!='color control':
            groups.setdefault(d['family'],[]).append(d)
    result = []
    for family, group in sorted(groups.items()):
        primary = [d for d in group if d['category']!='other crossing']
        check(len(primary)==1, 'Expected one primary reaction in '+family)
        expected = set(combinations(sorted(family.split()),2))
        for d in group:
            beams, daughters = identity(d['process'])
            check(' '.join(sorted(crossed(beams+daughters)))==family and beams in expected,
                  'Wrong or repeated reaction in '+family)
            expected.remove(beams)
        check(not expected, 'Missing beam choices in '+family)
        points = [d['process'] for d in group if d['point']!='compared']
        rates = [d['process'] for d in group if d['integrated']!='compared' and family not in NULLS]
        count = sum(complete_reaction(d) for d in group)
        result.append(dict(family=family,primary=primary[0]['process'],
                           primary_complete=int(complete_reaction(primary[0])),
                           crossings=len(group),point_compared=len(group)-len(points),
                           rate_required=0 if family in NULLS else len(group),
                           rate_compared=sum(d['integrated']=='compared' for d in group),
                           complete=count,all_complete=int(count==len(group)),
                           outstanding_points=' | '.join(points),outstanding_rates=' | '.join(rates)))
    return result


def write_families(rows, output):
    report = family_summary(rows)
    check(len(report)==297,'Incomplete physical family inventory')
    with output.open('w') as stream:
        writer = csv.DictWriter(stream,fieldnames=list(report[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(report)
    print('Families with every crossing complete',sum(r['all_complete'] for r in report),
          'of',len(report))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('inventory',type=Path)
    p.add_argument('--radiation',type=Path)
    p.add_argument('--inclusive-points',type=Path,nargs=4,metavar=('EW','NU','QCD','NU_QCD'))
    p.add_argument('--finite',type=Path)
    p.add_argument('--finite-native-precision',type=Path,nargs=2,action='append',default=[],
                   metavar=('ORIGINAL','FIXED'),
                   help='Pair a flagged --finite-supplement with its native precision replay')
    p.add_argument('--finite-native-beams',type=Path,nargs=2,action='append',default=[],
                   metavar=('FLAGGED','REPEAT'),
                   help='Check a fixed-precision native repeat with a verified fixed-beam card')
    p.add_argument('--finite-fixed-survey',type=Path,action='append',default=[],
                   help='Check a stock quadruple-precision supplement against its compiled beam card and grids')
    p.add_argument('--finite-supplement',type=Path,action='append',default=[],
                   help='One independently audited finite-scattering/supplemental.py result')
    p.add_argument('--inverse-points',type=Path,action='append',default=[])
    p.add_argument('--annihilation-points',type=Path)
    p.add_argument('--annihilation-direct',type=Path,action='append',default=[])
    p.add_argument('--induced-probes',type=Path)
    for kind in ('null','beam','precision','precision-beam'):
        p.add_argument('--induced-'+kind+'-replay',type=Path)
    p.add_argument('--neutral-probes',type=Path)
    p.add_argument('--quark-lepton-points',type=Path,action='append',default=[])
    p.add_argument('--gluon-points',type=Path,action='append',default=[])
    p.add_argument('--compton-points',type=Path,action='append',default=[])
    p.add_argument('--w-points',type=Path)
    p.add_argument('--transfer-points',type=Path,action='append',default=[])
    p.add_argument('--extra',type=Path,action='append',default=[])
    p.add_argument('--madfks',type=Path,action='append',default=[])
    p.add_argument('--madfks-repeat',type=Path,action='append',default=[])
    p.add_argument('--madfks-confirm',type=Path,nargs=2,action='append',default=[],
                   metavar=('HOST_REPEAT','NATIVE_REPEAT'),
                   help='Compare two sector reports with the same exports and independent native surveys')
    p.add_argument('--madfks-hosts',type=Path,nargs=2,action='append',default=[],
                   metavar=('INITIAL_EXPORT','REPEAT_EXPORT'),
                   help='Audit signed public components for each --madfks-confirm reaction')
    p.add_argument('--madfks-replicas',type=Path,action='append',default=[],metavar='PLAN',
                   help='Audit all planned native replicas and a further pair of exported host surveys')
    p.add_argument('--interference-repeat',type=Path,action='append',default=[])
    p.add_argument('--native-repeat',type=Path,action='append',default=[])
    p.add_argument('--precision-repeat',type=Path,action='append',default=[],
                   help='One host_repeat.py record for a low-statistics interference survey')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--families-output',type=Path,
                   help='Summarize all beam choices and list unfinished checks by family')
    p.add_argument('--require-complete',choices=('families','crossings'))
    a=p.parse_args()
    items = inventory(table(a.inventory))
    if a.inclusive_points:
        inclusive_points(items,a.inclusive_points)
    if a.radiation:
        for r in table(a.radiation):
            if not r['process']:
                continue
            d = items[identity(r['process'])]
            check(d['category']=='radiation' and d['family']==r['incoming_family'] and
                  d['point']=='pending','Unexpected radiation reaction')
            if r['status']=='PASS':
                check(int(r['virtual_checks'])>0 and int(r['real_checks'])>0 and
                      all(0<=float(r[c])<1e-7 for c in
                          ('max_real_relative','max_virtual_over_born','max_pole_over_born')),
                      'Missing or failed radiation points')
                for k in ('max_virtual_over_born','max_real_relative','max_pole_over_born'):
                    d[k] = r[k]
                d['point']='compared'
                d['virtual_checks']=r['virtual_checks']
                d['real_checks']=r['real_checks']
            else:
                d['point']='review' if r['status'] in ('FAIL','REVIEW') else 'pending'
    if a.finite:
        add_finite(items,table(a.finite))
    for path in a.extra:
        add_finite(items,table(path),extra=True)
    for path in a.inverse_points:
        inverse_points(items,table(path))
    if a.annihilation_points:
        annihilation_points(items,table(a.annihilation_points))
    for path in a.annihilation_direct:
        direct_annihilation(items,table(path))
    for path in a.quark_lepton_points:
        quark_lepton_points(items,table(path))
    for path in a.gluon_points:
        gluon_points(items,table(path))
    for path in a.compton_points:
        compton_points(items,table(path))
    for path in a.transfer_points:
        transfer_points(items,table(path))
    if a.w_points:
        w_points(items,table(a.w_points))
    if a.neutral_probes:
        neutral_probes(items,table(a.neutral_probes))
    if a.induced_probes:
        induced_probes(items,table(a.induced_probes))
    for kind in ('null','beam','precision','precision_beam'):
        path=getattr(a,'induced_'+kind+'_replay')
        if path:
            induced_replay(items,table(path),kind)
    for path in a.madfks:
        add_fks(items,table(path))
    for path in a.madfks_repeat:
        review_repeat(items,table(path))
    for first,second in a.madfks_confirm:
        madfks_confirmations(items,first,second)
    if a.madfks_hosts:
        confirmation_hosts(items,a.madfks_hosts)
    for path in a.madfks_replicas:
        madfks_replicas(items,path)
    for path in a.interference_repeat:
        repeat_interference(items,table(path))
    for path in a.native_repeat:
        review_repeat(items,table(path),native=True)
    fixed = {old.resolve(): new for old,new in a.finite_native_precision}
    check(len(fixed)==len(a.finite_native_precision), 'Duplicate native precision replay')
    beams = {old.resolve(): new for old,new in a.finite_native_beams}
    check(len(beams)==len(a.finite_native_beams), 'Duplicate native beam replay')
    for path in a.finite_supplement:
        new = fixed.pop(path.resolve(), None)
        repeat = beams.pop((new or path).resolve(), None)
        add_supplement(items,table(path),table(new) if new else None,
                       table(repeat) if repeat else None)
    check(not fixed, 'Unmatched native precision replay')
    check(not beams, 'Unmatched native beam replay')
    for path in a.finite_fixed_survey:
        row, = table(path)
        verify_fixed_survey(row)
        add_supplement(items, [row])
        items[identity(row['process'])]['fixed_beam_card'] = 'verified'
    for path in a.precision_repeat:
        finite_precision_repeat(items,table(path))
    for d in items.values():
        survey_precision(d)
    if a.families_output:
        check(a.output.resolve()!=a.families_output.resolve(),'Choose separate reaction and family reports')
        write_families(items.values(), a.families_output)
    summary = Counter()
    with a.output.open('w') as stream:
        w=csv.DictWriter(stream,fieldnames=dict.fromkeys(k for d in items.values() for k in d),
                         delimiter='\t',lineterminator='\n')
        w.writeheader()
        for d in items.values():
            w.writerow(d)
            complete = complete_reaction(d)
            if d['category']!='color control':
                for level in (['crossings'] if d['category']=='other crossing' else ['crossings','families']):
                    summary[level,'complete']+=int(complete)
                    summary[level,'point']+=int(d['point']=='compared')
                    summary[level,'integrated']+=int(d['integrated']=='compared')
    for level,n in [('families',297),('crossings',1553)]:
        print(level,n,*[f'{k}={summary[level,k]}' for k in ('point','integrated','complete')])
        if a.require_complete==level and summary[level,'complete']!=n:
            raise SystemExit('Incomplete '+level)


if __name__=='__main__':
    main()
