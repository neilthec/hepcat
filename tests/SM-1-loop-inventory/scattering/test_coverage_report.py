"""A public export is neither a point comparison nor an integrated rate."""
import csv
import json
import math
from pathlib import Path
import shutil
import tempfile
import tarfile
import unittest

import coverage_report as cov


def item(name,category):
    legs = name.replace(' -> ',' ').split()
    return {cov.key(legs):dict(family=' '.join(sorted(cov.crossed(legs))),
                               point='pending', integrated='pending',
                               reference='',category=category)}


class Evidence(unittest.TestCase):
    def setUp(self):
        self.name = 'e E -> m M'
        self.items = item(self.name, 'inclusive')
        self.rate = dict(process=self.name,status='compared',native_pb='7',native_error_pb='0.4',
                         n_calchep_pb='8',n_calchep_error_pb='0.3',n_calchep_calls='20',
                         n_calchep_pull='2',MadEvent_pb='7',MadEvent_error_pb='0.2',
                         MadEvent_pull='0',MadEvent_calls='31')

    def test_primary_and_crossing_coverage_are_distinct(self):
        primary=dict(family='A A Z Z',process='A A -> Z Z',category='finite',
                     point='compared',integrated='compared')
        mixed=dict(primary,process='A Z -> A Z',category='other crossing',point='review')
        reverse=dict(primary,process='Z Z -> A A',category='other crossing',integrated='pending')
        rows=[primary,mixed,reverse,dict(category='color control')]
        report,=cov.family_summary(rows)
        self.assertEqual((report['primary_complete'],report['all_complete'],report['complete']),(1,0,1))
        self.assertEqual(report['outstanding_points'],mixed['process'])
        self.assertEqual(report['outstanding_rates'],reverse['process'])
        for group in ([primary,mixed],[primary,mixed,mixed],[primary,mixed,dict(reverse,process='Z Z -> h h')]):
            with self.assertRaises(ValueError):
                cov.family_summary(group)
        mixed['point']=reverse['integrated']='compared'
        self.assertEqual(cov.family_summary(rows)[0]['all_complete'],1)

    def test_verified_zero_needs_direct_evidence_for_each_beam(self):
        primary=dict(family='A A A h',process='A A -> A h',category='zero',
                     point='compared',integrated='inapplicable',reference='MadLoop zero')
        reverse=dict(primary,process='A h -> A A',category='other crossing')
        report,=cov.family_summary([primary,reverse])
        self.assertEqual((report['all_complete'],report['rate_required']),(1,0))
        for change in (dict(point='pending'),dict(reference='')):
            self.assertFalse(cov.complete_reaction(dict(reverse,**change)))

    def test_precision_repeat_requires_same_grid_and_new_statistics(self):
        scale=389379338./389379660.
        original=dict(point='compared', integrated='compared', reference='MadLoop quadrature',
                      madloop_16_pb=2., CH_pb=2.05, CH_error_pb=.25, ME_pb=1.9, ME_error_pb=.35)
        pair=cov.identity('h h -> h h')
        repeat=dict(process='h h -> h h', status='REPEAT_AGREES', initial_seed=1, repeat_seed=1980,
                    madloop_16_pb=2., madloop_8_pb=2.01,
                    initial_ch_pb=2.05, initial_ch_error_pb=.25, initial_ch_calls=22,
                    initial_me_pb=1.9, initial_me_error_pb=.35, initial_me_calls=31,
                    ch_pb=2./scale, ch_error_pb=.04/scale, ch_calls=125, ch_pull=0.,
                    me_pb=1.98, me_error_pb=.02, me_calls=158, me_pull=-1.)
        for change in (dict(initial_seed=1980),dict(me_calls=30),dict(me_pull=0.),
                       dict(madloop_16_pb=2.4),dict(initial_ch_pb=2.03)):
            with self.assertRaises(ValueError):
                cov.finite_precision_repeat({pair:dict(original)}, [dict(repeat,**change)])
        items={pair:dict(original)}
        cov.finite_precision_repeat(items,[repeat])
        cov.survey_precision(items[pair])
        self.assertEqual(items[pair]['ME_error_over_reference'],.01)
        self.assertEqual(items[pair]['ME_pb'],1.9)
        self.assertEqual(items[pair]['integrated'],'compared')
        with self.assertRaises(ValueError):
            cov.finite_precision_repeat(items,[repeat])
        items={pair:dict(original)}
        cov.finite_precision_repeat(items,[dict(repeat,madloop_8_pb=3.,status='GRID_REVIEW')])
        self.assertEqual(items[pair]['integrated'],'review')

    def test_precision_uses_repeats_and_preserves_negative_rates(self):
        d = dict(integrated='compared', native_pb='-2', native_error_pb=.5,
                 confirm_pb='-2.5', confirm_error_pb=.25, CH_error_pb=.75,
                 ME_error_pb=1., ME_repeat_error_pb=.125)
        cov.survey_precision(d)
        self.assertEqual(d['native_error_over_reference'],.1)
        self.assertEqual(d['CH_error_over_reference'],.3)
        self.assertEqual(d['ME_error_over_reference'],.05)
        self.assertEqual(d['native_pb'],'-2')
        for state,ref in [('pending',5),('compared',0)]:
            d = dict(integrated=state, madloop_16_pb=str(ref), CH_error_pb=.1)
            cov.survey_precision(d)
            self.assertNotIn('CH_error_over_reference',d)

    def test_check_fixed_survey_from_export_archive(self):
        # An export includes a second (host) MadEvent project. Its compiled
        # beam settings and grid may not supply the independent evidence.
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            folder = root/'native'
            folder.mkdir()
            row = dict(process='Z Z -> A A',method='MG5_aMC_stock',native_dir=folder,
                       reduction=4,seed=121,randinit=124,native_pb=1.,native_error_pb=.03,
                       native_calls=120,samples=120,iterations=3,madloop_calls=140,
                       stability_unknown=140,stable=0,rescued=0,exceptional=0)
            data = dict(legs=['Z','Z','A','A'],seed=121,
                        run_card=dict(CTModeRun=4,iseed=121,survey_randinit=124))
            (folder/'inputs.json').write_text(json.dumps(data))
            (folder/'rates.tsv').write_text('process\thost\tvalue_pb\terror_pb\tcalls\n'
                                            'Z Z -> A A\tMG5_aMC\t1.\t0.03\t120\n')
            (folder/'madloop_status.tsv').write_text(
                'grid\tsamples\titerations\tmadloop_calls\tstability_unknown\tstable\trescued\texceptional\n'
                'P0/G1\t120\t3\t140\t140\t0\t0\t0\n')
            card = ("PDLABEL = 'none'\nPDSUBLABEL(1) = 'none'\nPDSUBLABEL(2) = 'none'\n"
                    "LPP(1) = 0\nLPP(2) = 0\nPB1 = 0\nPB2 = 0\n")
            grid = ('0 0 0 120 0 3\n<n_evals>140</n_evals>'
                    '<h_return_code>0,140,0,0,0</h_return_code>'
                    '<t_return_code>0,0,0,0,140</t_return_code>')
            def pack(compiled=card, result=grid):
                base = './project/integration/'
                with tarfile.open(root/'log.tgz','w:gz') as arc:
                    for name in ('inputs.json','rates.tsv','madloop_status.tsv'):
                        arc.add(folder/name,arcname=base+'native/'+name)
                    for dirname, settings, counters in [('me-scattering/',card,grid),
                                                         ('native/process/',compiled,result)]:
                        for name, value in [('Source/run_card.inc',settings),
                                            ('SubProcesses/P0/G1/results.dat',counters)]:
                            if value is not None:
                                (root/'data').write_text(value)
                                arc.add(root/'data',arcname=base+dirname+name)
            pack()
            self.assertEqual(cov.verify_fixed_survey(row)['legs'],data['legs'])
            for edit in ({'reduction':1},{'seed':137},{'native_pb':2.},{'native_calls':119}):
                with self.subTest(edit=edit), self.assertRaises(ValueError):
                    cov.verify_fixed_survey(dict(row,**edit))
            (folder/'run_card.inc').write_text(card.replace('none','eva'))
            with self.assertRaisesRegex(ValueError,'Conflicting'):
                cov.verify_fixed_survey(row)
            (folder/'run_card.inc').unlink()
            for settings, result in ((None,grid),(card,None),(card.replace('none','eva'),grid),
                                     (card,grid.replace('0,0,0,0,140','0,1,0,0,139'))):
                pack(settings,result)
                with self.assertRaises(ValueError):
                    cov.verify_fixed_survey(row)
            pack()
            (folder/'inputs.json').write_text(json.dumps(dict(data,energy=550)))
            with self.assertRaisesRegex(ValueError,'Mismatched native archive'):
                cov.verify_fixed_survey(row)

    def test_finite_supplement_requires_matched_stable_survey(self):
        name = 'h ne -> h ne'
        def original():
            items = item(name, 'other crossing')
            cov.add_finite(items, [dict(process=name, status='INCOMPLETE')], extra=True)
            return items
        scale = 389379338./389379660.
        report = dict(process=name, method='MG5_aMC_full_weight', status='SUPPLEMENT_AGREES',
                      seed=7000, host_seed=41, config=1, amplitudes=13, flows=1, spins=4,
                      divisor=2, iterations=4, samples=160, madloop_calls=171, stable=169,
                      exceptional=0, rescued=2, stability_unknown=0, max_point_relative=2e-9,
                      madloop_8_pb=1.999, madloop_16_pb=2., native_dir='rerun',
                      ch_pb=2./scale, ch_error_pb=.03/scale, ch_calls=144,
                      me_pb=2., me_error_pb=.03, me_calls=256, ch_pull=0., me_pull=0.,
                      native_pb=2.04, native_error_pb=.04, native_calls=160, native_pull=1.,
                      ch_native_pull=-.8, me_native_pull=-.8)
        items = original()
        cov.add_supplement(items, [report])
        d = items[cov.identity(name)]
        self.assertEqual((d['point'], d['integrated']), ('compared', 'compared'))
        self.assertEqual(d['original_status'], 'INCOMPLETE')
        self.assertEqual(d['supplement_method'], 'MG5_aMC_full_weight')
        with self.assertRaises(ValueError):
            cov.add_supplement(items, [report])
        def flagged():
            items = original()
            items[cov.identity(name)].update(notes='NATIVE_REVIEW', integrated='review',
                 point='compared', native_pb='59', native_error_pb='22', native_calls=120,
                 madloop_16_pb='2', CH_pb=2./scale, ME_pb=2.)
            return items
        items = flagged()
        cov.add_supplement(items, [report])
        d = items[cov.identity(name)]
        self.assertEqual((d['original_native_pb'], d['native_pb']), ('59', 2.04))
        self.assertEqual((d['original_native_calls'],d['native_calls']), (120,160))
        for change in (dict(ch_pb=2.1), dict(native_error_pb=2), dict(madloop_16_pb=2.1)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                cov.add_supplement(flagged(), [dict(report, **change)])
        def point_flag():
            items = original()
            d = items[cov.identity(name)]
            d.update(notes='POINT_REVIEW,GRID_REVIEW', point='review', integrated='review',
                     max_point_relative=.001, madloop_16_pb=2.02)
            for prefix, source in (('native','native'),('CH','ch'),('ME','me')):
                for k in ('_pb','_error_pb','_calls'):
                    d[prefix+k] = report[source+k]
            raw = dict(process=name,job='point-1',status='POINT_REVIEW',points=24,
                       max_point_relative=.001,max_single=0,max_double=0,
                       stability_codes='211',CTModeRun=-1)
            cov.induced_probes(items,[raw])
            fixed = dict(raw,index='12',job='point-2',raw_job='point-1',raw_CTModeRun=-1,
                         CTModeRun=4,raw_max_point_relative=.001,max_host_change=0.,
                         max_point_relative=2e-9,stability_codes='120',status='REPLAY_AGREES')
            cov.induced_replay(items,[fixed],'precision')
            return items
        replay = dict(report,reference_grid='quad/point-2/12/points.tsv',max_single=0,max_double=0)
        for change in (dict(reference_grid='quad/point-2/13/points.tsv'),dict(max_single=1),
                       dict(native_calls=161,samples=161),dict(ch_calls=300)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                cov.add_supplement(point_flag(),[dict(replay,**change)])
        items = point_flag()
        cov.add_supplement(items,[replay])
        d = items[cov.identity(name)]
        self.assertEqual((d['original_max_point_relative'],d['max_point_relative']),(.001,2e-9))
        self.assertEqual((d['integrated'],d['point']),('compared','compared'))
        # A bad native integral must leave the original rates in review, even when
        # a separate precision replay has verified the direct point comparison.
        failed = dict(replay, status='RATE_REVIEW')
        items = point_flag()
        cov.add_supplement(items, [failed])
        d = items[cov.identity(name)]
        self.assertEqual((d['point'], d['integrated']), ('compared','review'))
        self.assertEqual((d['original_madloop_16_pb'],d['madloop_16_pb']), (2.02,2.))
        for change in (dict(max_point_relative=1.1e-7),dict(max_double=1),
                       dict(native_error_pb=.5),dict(me_calls=200)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                cov.add_supplement(point_flag(),[dict(failed, **change)])

        with tempfile.TemporaryDirectory() as temp:
            old, new = Path(temp)/'old', Path(temp)/'new'
            before = dict(failed, method='MG5_aMC_stock', reduction=-1, randinit=7003,
                          native_dir=old, host_dir='exported', native_pb=7., native_pull=125.,
                          ch_native_pull=-100.,me_native_pull=-100.)
            after = dict(before, reduction=4, native_dir=new, status='SUPPLEMENT_AGREES',
                         native_pb=2.04,native_pull=1.,ch_native_pull=-.8,me_native_pull=-.8)
            def pair(**overrides):
                items = point_flag()
                items[cov.identity(name)]['native_pb'] = 7.
                cov.add_supplement(items,[before],[dict(after, **overrides)])
                return items[cov.identity(name)]
            for r in (before,after):
                folder = r['native_dir']
                folder.mkdir()
                data = dict(legs=name.replace(' -> ',' ').split(),seed=7000,energy=500.,
                            run_card=dict(iseed=7000,survey_randinit=7003,CTModeRun=r['reduction']))
                (folder/'inputs.json').write_text(json.dumps(data))
                (folder/'rates.tsv').write_text(
                    'process\thost\tvalue_pb\terror_pb\tcalls\n'
                    f"{name}\tMG5_aMC\t{r['native_pb']}\t0.04\t160\n")
            (new/'madloop_status.tsv').write_text(
                'grid\tsamples\titerations\tmadloop_calls\tstability_unknown\tstable\trescued\texceptional\n'
                'P1/G1\t160\t4\t171\t0\t169\t2\t0\n')
            result = new/'process/SubProcesses/P1/G1/results.dat'
            result.parent.mkdir(parents=True)
            record = ('0 0 0 160 0 4\n<n_evals>171</n_evals>'
                      '<h_return_code>0,0,169,2,0</h_return_code>'
                      '<t_return_code>0,0,21,0,150</t_return_code>')
            result.write_text(record)
            d = pair()
            self.assertEqual((d['integrated'],d['original_native_pb'],d['native_pb']),
                             ('compared',7.,2.04))
            self.assertEqual(pair(status='RATE_REVIEW')['integrated'], 'review')
            # First replay fixes the precision but still fails. Preserve it
            # while testing a second run with compiled beam settings.
            fixed = Path(temp)/'beams'
            shutil.copytree(new, fixed)
            alias = Path(temp)/'same-folder'
            alias.symlink_to(old, target_is_directory=True)
            def beam_pair(**changes):
                initial = dict(before, host_dir=old)
                intermediate = dict(after, host_dir=alias, status='RATE_REVIEW',
                                    native_pb=5., native_pull=75.)
                repeat = dict(after,host_dir=old,native_dir=fixed)
                repeat.update(changes)
                items = point_flag()
                items[cov.identity(name)]['native_pb'] = 7.
                cov.add_supplement(items,[initial],[intermediate],[repeat])
                return items[cov.identity(name)]
            ok = (new/'rates.tsv').read_text()
            (new/'rates.tsv').write_text(ok.replace('2.04','5.0'))
            with self.assertRaisesRegex(ValueError, 'Missing compiled beam card'):
                beam_pair()
            card = ("PDLABEL = 'none'\nPDSUBLABEL(1) = 'none'\nPDSUBLABEL(2) = 'none'\n"
                    "LPP(1) = 0\nLPP(2) = 0\nPB1 = 0\nPB2 = -100\n")
            for bad in (card.replace('none','eva',1),card.replace('PB1 = 0','PB1 = 10'),
                        card.replace('LPP(2) = 0','LPP(2) = 1')):
                (fixed/'run_card.inc').write_text(bad)
                with self.assertRaisesRegex(ValueError,'compiled'):
                    beam_pair()
            (fixed/'run_card.inc').write_text(card)
            checked = beam_pair()
            self.assertEqual((checked['original_native_pb'],checked['before_beam_pb'],
                              checked['native_pb'],checked['integrated']), (7.,5.,2.04,'compared'))
            self.assertEqual(beam_pair(status='RATE_REVIEW')['integrated'], 'review')
            for change in (dict(seed=500),dict(reduction=-1),dict(host_dir=new)):
                with self.assertRaises(ValueError):
                    beam_pair(**change)
            (new/'rates.tsv').write_text(ok)
            for change in (dict(seed=7001),dict(reference_grid='other'),dict(native_pb=2.07),
                           dict(reduction=-1),dict(native_pull=2.),dict(ch_error_pb=.5)):
                with self.subTest(change=change), self.assertRaises(ValueError):
                    pair(**change)
            (new/'inputs.json').write_text(json.dumps(dict(data,energy=600.)))
            with self.assertRaisesRegex(ValueError,'physics'):
                pair()
            (new/'inputs.json').write_text(json.dumps(data))
            for bad in (record.replace('0,0,21','0,1,20'),record.replace('169,2,0','169,1,1'),
                        record.replace('160 0 4','160 0 2')):
                result.write_text(bad)
                with self.assertRaises(ValueError):
                    pair()
            result.write_text(record)
            with tarfile.open(new/'log.tgz','w:gz') as arc:
                arc.add(result,arcname='./native/process/SubProcesses/P1/G1/results.dat')
            (new/'process').rename(new/'archived')
            self.assertEqual(pair()['integrated'],'compared')
            with tarfile.open(new/'log.tgz','w:gz'):
                pass
            with self.assertRaisesRegex(ValueError,'Missing native grid'):
                pair()
        for change in (dict(seed=41), dict(samples=123), dict(me_native_pull=0),
                       dict(ch_error_pb=0.), dict(exceptional=1), dict(max_point_relative=1e-5),
                       dict(flows=0), dict(madloop_8_pb=2.4)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                cov.add_supplement(original(), [dict(report, **change)])
        items = original()
        cov.add_supplement(items, [dict(report, status='RATE_REVIEW')])
        self.assertEqual(items[cov.identity(name)]['integrated'], 'review')

    def test_inclusive_quarks_need_both_orders(self):
        name="ne Ne -> b B"
        items=item(name,"inclusive")
        row=dict(self.rate,process=name,corrections="QED")
        with self.assertRaises(ValueError):
            cov.add_fks(items,[row])
        cov.add_fks(items,[dict(row,corrections="QCD+QED")])
        self.assertEqual(items[cov.identity(name)]["integrated"],"compared")

    def test_w_points_require_physical_helicities_on_both_sides(self):
        for name,spins in [('A W+ -> W+ Z',54),('W- W- -> W- W-',81),('W+ W- -> h h',9)]:
            r=dict(process=name,fixed_spin_count=str(16*spins),average_count='16',
                   status='compared',max_scaled_error='1e-9')
            rows=item(name,'other crossing')
            cov.w_points(rows,[r])
            d=rows[cov.identity(name)]
            self.assertEqual((d['point'],d['integrated']),('compared','pending'))
            with self.assertRaises(ValueError):
                cov.w_points(rows,[r])
            for change in (dict(average_count='2'),dict(fixed_spin_count='4'),
                           dict(max_scaled_error='nan'),dict(max_scaled_error='2e-8'),
                           dict(process='A W+ -> W- Z'),dict(process='A Z -> W+ W-'),
                           dict(process='A Z -> h h'),dict(status='pending')):
                with self.subTest(name=name,change=change),self.assertRaises(ValueError):
                    cov.w_points(item(change.get('process',name),'other crossing'),[dict(r,**change)])

    def test_inventory(self):
        counts = cov.Counter(group for name,group in cov.index().values())
        self.assertEqual(counts, dict(inclusive=45,radiation=197,zero=6,finite=49))
        self.assertEqual(sum(cov.weight(f.split())=='loop squared'
                             for f,(_,k) in cov.index().items() if k=='finite'),34)

    def test_point_and_reaction_are_separate(self):
        inv = 'm M -> e E'
        self.items.update(item(inv,'other crossing'))
        cov.add_fks(self.items,[dict(self.rate,process='E e -> M m')])
        d=self.items[cov.identity(self.name)]
        self.assertEqual(d['point'],'pending')
        self.assertEqual(d['integrated'],'compared')
        self.assertEqual(self.items[cov.identity(inv)]['integrated'],'pending')
        with self.assertRaises(ValueError):
            cov.add_fks(self.items,[self.rate])

    def test_no_pass_without_audited_rates(self):
        for update in [dict(MadEvent_pb=''),dict(n_calchep_error_pb='0'),
                       dict(native_pb='nan'),dict(n_calchep_pull='0'),
                       dict(MadEvent_calls='0'),dict(n_calchep_pb='20')]:
            with self.subTest(update=update), self.assertRaises(ValueError):
                cov.add_fks(item(self.name,'inclusive'), [dict(self.rate,**update)])

    def test_no_implicit_inverse_points(self):
        row=dict(process='m M -> e E',status='compared',fixed_spin_count='64',
                 average_count='4',max_scaled_error='1e-14')
        items=item(row['process'],'other crossing')
        with self.assertRaises(ValueError):
            cov.inverse_points(items,[dict(row,fixed_spin_count='63')])
        cov.inverse_points(items,[row])
        self.assertEqual(items[cov.identity(row['process'])]['integrated'],'pending')

    def test_no_pass_by_quadrature_alone_for_induced(self):
        label='A A -> A A'
        sample=dict(process=label, status='PASS', n_calchep_pb='1',ch_error_pb='.2',
                    madevent_pb='1',me_error_pb='.3',max_relative_diff='2e-15',
                    madloop_16_pb='1',madloop_8_pb='1')
        with self.assertRaises(ValueError):
            cov.add_finite(item(label,'finite'),[sample])
        items=item(label,'finite')
        cov.add_finite(items,[dict(sample,native_pb='1',native_error_pb='.1',native_calls='800')])
        self.assertEqual(items[cov.identity(label)]['integrated'],'compared')

        items=item(label,'finite')
        cov.add_finite(items,[dict(sample,native_pb='17',native_error_pb='12',native_calls='800')])
        self.assertEqual(items[cov.identity(label)]['integrated'],'review')

    def test_primary_native_confirmation_keeps_both_surveys(self):
        label='A A -> A A'
        initial=dict(process=label, status='PASS', n_calchep_pb='1',ch_error_pb='.2',
                     madevent_pb='1',me_error_pb='.3',max_relative_diff='2e-15',
                     madloop_16_pb='1',madloop_8_pb='1',madevent_job='me-12',
                     native_pb='.9',native_error_pb='.1',native_calls='800',
                     native_vs_ml='-1',confirm_job='confirm-34')
        def record(row):
            items=item(label,'finite')
            cov.add_finite(items,[row])
            return items[cov.identity(label)]
        pending=record(dict(initial,status='CONFIRM_MISSING'))
        self.assertEqual((pending['integrated'],pending['notes'],pending['confirm_job']),
                         ('pending','CONFIRM_MISSING','confirm-34'))
        self.assertNotIn('confirm_calls',pending)
        follow=dict(initial,confirm_pb='1.05',confirm_error_pb='.05',confirm_calls='2500',
                    ch_vs_confirm=str(-.05/math.hypot(.2,.05)),
                    me_vs_confirm=str(-.05/math.hypot(.3,.05)),confirm_vs_ml='1')
        d=record(follow)
        self.assertEqual(d['integrated'],'compared')
        for field in ('madevent_job','native_pb','native_error_pb','native_vs_ml',
                      'confirm_job','confirm_pb','confirm_error_pb','ch_vs_confirm',
                      'me_vs_confirm','confirm_vs_ml'):
            self.assertEqual(d[field],follow[field])
        self.assertEqual((d['native_calls'],d['confirm_calls']),(800,2500))
        for bad in (initial,dict(follow,confirm_job=''),dict(follow,confirm_calls=''),
                    dict(follow,confirm_calls='0'),dict(follow,confirm_error_pb=''),
                    dict(follow,confirm_pb=''),dict(follow,confirm_vs_ml='3')):
            with self.subTest(row=bad), self.assertRaises(ValueError):
                record(bad)

    def test_zero_error_requires_independent_angular_evidence(self):
        label='A A -> A A'
        flat=dict(process=label,status='PASS',n_calchep_pb=389379660./389379338.,
                  ch_error_pb='0', ch_calls=120, madevent_pb=1.,me_error_pb=.02,
                  madloop_8_pb=1.,madloop_16_pb=1., max_relative_diff=4e-14,
                  native_pb=1.,native_error_pb=.04,native_calls=720,
                  constant_pb=1.,constant_max_relative=4e-14,constant_points=24)
        items=item(label,'finite')
        cov.add_finite(items,[flat])
        d=items[cov.identity(label)]
        self.assertEqual((d['integrated'],d['CH_error_pb'],d['CH_calls']),('compared','0',120))
        for change in (dict(n_calchep_pb=1.),dict(constant_points=23),dict(constant_pb=''),
                       dict(constant_max_relative=1e-7),dict(ch_calls=0),dict(madloop_8_pb=1.1),
                       dict(native_error_pb=0.)):
            with self.subTest(change=change),self.assertRaises(ValueError):
                cov.add_finite(item(label,'finite'),[dict(flat,**change)])
        with self.assertRaises(ValueError):
            cov.rates({},flat,'n_calchep','madevent')

    def test_chiral_spins(self):
        name='Ne e -> Nm m'
        items=item(name,'other crossing')
        row=dict(process=name,status='compared',fixed_spin_count=16,
                 average_count=4,max_scaled_error='1e-11')
        with self.assertRaises(ValueError):
            cov.inverse_points(items,[dict(row,fixed_spin_count=64)])
        cov.inverse_points(items,[row])
        self.assertEqual(items[cov.identity(name)]['fixed_spin_count'],16)

    def test_keep_initial_estimate(self):
        initial=dict(self.rate,n_calchep_pb=10,status='review')
        cov.add_fks(self.items,[initial])
        d=self.items[cov.identity(self.name)]
        d['point']='compared'
        with self.assertRaises(ValueError):
            cov.review_repeat(self.items,[self.rate])
        repeat=dict(self.rate,n_calchep_calls=500,MadEvent_calls=2000)
        cov.review_repeat(self.items,[repeat])
        self.assertEqual(d['integrated'],'compared')
        self.assertEqual(d['CH_pb'],10)
        self.assertEqual(d['CH_pull'],6.)
        self.assertEqual(d['CH_repeat_pb'],'8')

    def madfks_confirmation(self, discrepant=False):
        # Both exports were rerun before independently increasing the statistics
        # of the native QCD and QED integrations. The latter includes the Born.
        name = 'e d -> e d'
        def orders(repeat):
            values = (-2.125, -8.1875)
            if repeat:
                values = (-2.0625, -8.1875) if discrepant else (-2., -8.)
            return [dict(process=name, run='102' if repeat else '101', index=str(22+i),
                         order=order, born=str(order=='QED'), seed=str((400 if repeat else 200)+i),
                         points='131072' if repeat else '32768', grid='4096' if repeat else '2048',
                         iterations='4', mint_rejected='0', angular_exponent='13', pole_pass='20',
                         soft_pass=str(2+2*i), soft_failure_fractions=','.join(['0.0']*(2+2*i)),
                         madloop_calls='32000' if repeat else '8000', rescued='0', exceptional='0',
                         signed_pb=str(values[i]), error_pb=str((.06,.08)[i]/(2 if repeat else 1)))
                    for i,order in enumerate(('QCD','QED'))]

        def summary(rows, initial=False):
            native = math.fsum(float(r['signed_pb']) for r in rows)
            error = math.hypot(*(float(r['error_pb']) for r in rows))
            row = dict(process=name, corrections='QCD+QED', spin_factor='1', notes='',
                       native_pb=str(native), native_error_pb=str(error), status='compared')
            for host, value, sigma, calls in [('n_calchep', -10., .015, 4096),
                                              ('MadEvent', -10.03125, .03125, 15360)]:
                if initial:
                    value, sigma, calls = value+.015625, 2*sigma, calls//4
                pull = (value-native)/math.hypot(sigma,error)
                if abs(pull)>3:
                    row['status']='review'
                row[host+'_pb'],row[host+'_error_pb']=str(value),str(sigma)
                row[host+'_calls'],row[host+'_pull']=str(calls),str(pull)
            return row

        old,new=orders(False),orders(True)
        items=item(name,'other crossing')
        cov.add_fks(items,[summary(old,initial=True)])
        items[cov.identity(name)]['point']='compared'
        return items,summary(old),old,summary(new),new

    def make_ensemble(self, root, values=(-10.0125,-9.9875), offset=0.):
        args = self.madfks_confirmation(discrepant=True)
        cov.confirm_madfks(*args)
        d = args[0][cov.identity(args[1]['process'])]
        name = args[1]['process']
        plan = dict(process=name,hosts=['base','repeat','fresh'],reports=['a','b'],
                    points=524288,grid=16384,replicas=[])
        def write(path, rows):
            path.parent.mkdir(exist_ok=True,parents=True)
            with path.open('w') as stream:
                w = csv.DictWriter(stream,fieldnames=rows[0],delimiter='\t')
                w.writeheader()
                w.writerows(rows)
        hosts = {}
        for i,prefix in enumerate(('', '_repeat', '_ensemble')):
            path = root/plan['hosts'][i]
            rates = []
            for label,h in [('CH','n_calchep'),('ME','MadEvent')]:
                if i==2:
                    val,err,calls = -10.+offset,.01,32000
                else:
                    val,err,calls = [d[label+prefix+k] for k in ('_pb','_error_pb','_calls')]
                rates.append(dict(host=h,process=name,value_pb=val,error_pb=err,calls=calls))
            write(path/'rates.tsv',rates)
            data = dict(status='available',legs=name.replace(' -> ',' ').split(),incoming_count=2,
                        seed=401+i,points=128*(i+1),iterations=4,radiation_samples=32,
                        sampling='signed smooth',abs_cos_max=.8)
            (path/'inputs.json').write_text(json.dumps(data))
            pieces = []
            for sign,seed in [('positive',401+i),('negative',15441+i)]:
                for row in rates:
                    pieces.append(dict(host=row['host'],square=sign,seed=seed,
                                       pb=0 if sign=='positive' else -float(row['value_pb']),
                                       error_pb=0 if sign=='positive' else row['error_pb'],
                                       calls=int(row['calls'])//2))
            write(path/'components.tsv',pieces)
            hosts[i] = rates
        for i,v in enumerate(values):
            run = str(110+i)
            orders = [dict(r,run=run,points='524288',grid='16384',error_pb=str((.012,.016)[j]),
                           seed=str(500+2*i+j),signed_pb=str((-2.,v+2.)[j]))
                      for j,r in enumerate(args[4])]
            plan['replicas'].append(dict(run=run,seeds={r['order']:int(r['seed']) for r in orders}))
            for j,folder in enumerate(plan['reports'],1):
                summary = dict(args[3],native_pb=v,native_error_pb=.02,status='compared')
                for row in hosts[j]:
                    h = row['host']
                    pull = (float(row['value_pb'])-v)/math.hypot(float(row['error_pb']),.02)
                    if abs(pull)>3:
                        summary['status']='review'
                    for key,field in zip(('_pb','_error_pb','_calls'),('value_pb','error_pb','calls')):
                        summary[h+key]=row[field]
                    summary[h+'_pull']=pull
                write(root/folder/run/'comparison.tsv',[summary])
                write(root/folder/run/'orders.tsv',orders)
        path = root/'plan.json'
        path.write_text(json.dumps(plan))
        return args[0],d,path

    def test_planned_native_rerun_is_checked_even_if_new_hosts_alone_would_pass(self):
        args = self.madfks_confirmation(discrepant=True)
        for row in (args[1],args[3]):
            row['n_calchep_pb']='-10.0625'
            row['n_calchep_pull']=str((-10.0625-float(row['native_pb'])) /
                                      math.hypot(.015,float(row['native_error_pb'])))
            row['status']='compared' if abs(float(row['n_calchep_pull']))<=3 else 'review'
        self.assertEqual((args[1]['status'],args[3]['status']),('compared','review'))
        cov.confirm_madfks(*args)
        d=args[0][cov.identity(args[1]['process'])]
        self.assertEqual(d['integrated'],'review')
        self.assertGreater(abs(d['CH_confirm_pull']),3)

    def test_replicas_preserve_confirmation_and_count_each_native_run_once(self):
        with tempfile.TemporaryDirectory() as folder:
            items,d,path=self.make_ensemble(Path(folder))
            cov.madfks_replicas(items,path)
            self.assertEqual(d['integrated'],'compared')
            self.assertEqual(float(d['confirm_pb']),-10.25)
            self.assertEqual(d['ensemble_pb'],-10.)
            self.assertAlmostEqual(d['ensemble_error_pb'],.02/math.sqrt(2))
            self.assertAlmostEqual(d['ensemble_scatter_pb'],.0125)
            self.assertEqual(len(json.loads(d['ensemble_runs'])),2)
            cov.survey_precision(d)
            self.assertEqual(d['ME_error_over_reference'],.001)
            with self.assertRaises(ValueError):
                cov.madfks_replicas(items,path)

    def test_signed_exports_bind_both_host_results(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            items,d,path=self.make_ensemble(root)
            pair = (root/'base',root/'repeat')
            for pairs in ([],[pair,pair],[(root/'base',root/'fresh')]):
                with self.assertRaises(ValueError):
                    cov.confirmation_hosts(items,pairs)
                self.assertNotIn('confirm_host_seeds',d)
            cov.confirmation_hosts(items,[pair])
            self.assertEqual(d['confirm_host_seeds'],'401,402')
            cov.madfks_replicas(items,path)
            self.assertEqual(d['integrated'],'compared')

    def test_independent_spin_scheduling_preserves_survey_inputs(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            items,d,_=self.make_ensemble(root)
            pair = (root/'base',root/'repeat')
            for directory, count in zip(pair,(1,4)):
                f=directory/'inputs.json'
                data=dict(json.loads(f.read_text()),provider='charged_boson',spin_workers=count)
                f.write_text(json.dumps(data))
            for change in (dict(spin_workers=0),dict(spin_workers=82),dict(spin_workers=True),
                           dict(provider='boson_pair'),dict(angular_map='poles'),
                           dict(abs_cos_max=.81),dict(spin_workers=None),{}):
                modified=dict(data,**change)
                if not change:
                    del modified['spin_workers']
                f.write_text(json.dumps(modified))
                with self.subTest(change=change),self.assertRaises(ValueError):
                    cov.confirmation_hosts(items,[pair])
                self.assertNotIn('confirm_spin_workers',d)
            f.write_text(json.dumps(data))
            cov.confirmation_hosts(items,[pair])
            self.assertEqual(d['confirm_spin_workers'],'1,4')
            self.assertEqual(d['confirm_host_seeds'],'401,402')

    def test_signed_components_with_exchanged_random_streams_are_dependent(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            items,d,path=self.make_ensemble(root)
            # Use the original negative stream for the positive repeat, and
            # the original positive stream for the negative repeat.
            f=root/'repeat'/'inputs.json'
            f.write_text(json.dumps(dict(json.loads(f.read_text()),seed=15441)))
            pieces=root/'repeat'/'components.tsv'
            rows=cov.table(pieces)
            for row in rows:
                row['seed']='15441' if row['square']=='positive' else '401'
            with pieces.open('w') as fp:
                w=csv.DictWriter(fp,fieldnames=rows[0],delimiter='\t')
                w.writeheader()
                w.writerows(rows)
            with self.assertRaisesRegex(ValueError,'reused host seed'):
                cov.confirmation_hosts(items,[(root/'base',root/'repeat')])
            with self.assertRaisesRegex(ValueError,'reused host seed'):
                cov.madfks_replicas(items,path)

    def test_reject_stale_component_rows_despite_unchanged_totals(self):
        for change in ('missing','duplicate','seed','value','calls','error','negative'):
            with self.subTest(change=change), tempfile.TemporaryDirectory() as folder:
                root=Path(folder)
                items,d,path=self.make_ensemble(root)
                pieces=root/'repeat'/'components.tsv'
                rows=cov.table(pieces)
                if change=='missing':
                    rows.pop()
                elif change=='duplicate':
                    rows[-1]=rows[1]
                else:
                    k,v={'seed':('seed','15441'),'value':('pb','1'),'calls':('calls','1'),
                         'error':('error_pb','nan'),'negative':('pb','-1')}[change]
                    rows[-1][k]=v
                with pieces.open('w') as f:
                    w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t')
                    w.writeheader()
                    w.writerows(rows)
                with self.assertRaises(ValueError):
                    cov.confirmation_hosts(items,[(root/'base',root/'repeat')])
                with self.assertRaises(ValueError):
                    cov.madfks_replicas(items,path)
                self.assertEqual(d['integrated'],'review')
                self.assertNotIn('ensemble_pb',d)

    def test_native_orders_expose_cancellations_in_the_sum(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            items,d,path=self.make_ensemble(root,values=(-10.,-10.))
            for report in ('a','b'):
                f=root/report/'110'/'orders.tsv'
                rows=cov.table(f)
                rows[0]['signed_pb']='-1'
                rows[1]['signed_pb']='-9'
                with f.open('w') as fp:
                    w=csv.DictWriter(fp,fieldnames=rows[0],delimiter='\t')
                    w.writeheader()
                    w.writerows(rows)
            cov.madfks_replicas(items,path)
            self.assertEqual(d['ensemble_max_pair_pull'],0)
            self.assertAlmostEqual(d['ensemble_QCD_max_pair_pull'],1/math.hypot(.012,.012))
            self.assertAlmostEqual(d['ensemble_QED_max_pair_pull'],1/math.hypot(.016,.016))

    def test_replicas_keep_disagreements_open(self):
        for estimates,offset in [((-10.,-10.),.06),((-10.1,-9.9),0.),((-10.12,-10.12),-.12)]:
            with self.subTest(estimates=estimates), tempfile.TemporaryDirectory() as folder:
                items,d,path=self.make_ensemble(Path(folder),estimates,offset)
                cov.madfks_replicas(items,path)
                self.assertEqual(d['integrated'],'review')

    def test_replicas_reject_mismatched_evidence(self):
        for change in ('seed','settings','missing','duplicate','pair','host','calls','cut','point','pull','native'):
            with self.subTest(change=change), tempfile.TemporaryDirectory() as folder:
                root=Path(folder)
                items,d,path=self.make_ensemble(root)
                plan=json.loads(path.read_text())
                f=root/'fresh'/'inputs.json'
                data=json.loads(f.read_text())
                if change=='missing':
                    plan['replicas'].pop()
                elif change=='duplicate':
                    plan['replicas'][0]=plan['replicas'][1]
                elif change=='settings':
                    plan['grid']*=2
                elif change=='seed':
                    data['seed']=401+15040
                elif change=='cut':
                    data['abs_cos_max']=.9
                elif change=='native':
                    plan['replicas'][0]['seeds']['QCD']=400
                    for label in ('a','b'):
                        order=root/label/'110'/'orders.tsv'
                        order.write_text(order.read_text().replace('500','400'))
                elif change=='pair':
                    order=root/'b'/'110'/'orders.tsv'
                    order.write_text(order.read_text().replace('500','900'))
                elif change=='host':
                    d['ME_repeat_pb']='1'
                elif change=='calls':
                    data['points']=128
                elif change=='pull':
                    summary=root/'b'/'110'/'comparison.tsv'
                    rows=cov.table(summary)
                    summary.write_text(summary.read_text().replace(rows[0]['MadEvent_pull'],'0'))
                else:
                    d['point']='review'
                f.write_text(json.dumps(data))
                path.write_text(json.dumps(plan))
                with self.assertRaises(ValueError):
                    cov.madfks_replicas(items,path)
                self.assertNotIn('ensemble_pb',d)
                self.assertEqual(d['integrated'],'review')

    def test_madfks_confirmation_preserves_the_original_surveys(self):
        args=self.madfks_confirmation()
        cov.confirm_madfks(*args)
        d=args[0][cov.identity('d e -> d e')]
        self.assertEqual(d['integrated'],'compared')
        self.assertEqual(float(d['native_pb']),-10.3125)
        self.assertEqual(float(d['CH_pb']),-9.984375)
        self.assertEqual(float(d['ME_pb']),-10.015625)
        self.assertEqual(float(d['confirm_pb']),-10.)
        self.assertEqual(float(d['CH_repeat_pb']),-10.)
        self.assertEqual(float(d['ME_repeat_pb']),-10.03125)

    def test_madfks_confirmation_keeps_a_discrepancy_open(self):
        args=self.madfks_confirmation(discrepant=True)
        self.assertEqual(args[3]['status'],'review')
        cov.confirm_madfks(*args)
        self.assertEqual(args[0][cov.identity('e d -> e d')]['integrated'],'review')

    def test_madfks_confirmation_rejects_invalid_evidence(self):
        for changes in (dict(seed='201'),dict(seed='401'),dict(points='32768'),
                        dict(process='e s -> e s'),dict(order='QED'),dict(born='True'),
                        dict(signed_pb='2'),dict(error_pb='.02'),dict(exceptional='1'),
                        dict(pole_pass='19')):
            with self.subTest(order=changes),self.assertRaises(ValueError):
                args=self.madfks_confirmation()
                args[4][0].update(changes)
                cov.confirm_madfks(*args)
        for changes in (dict(n_calchep_pull='1'),dict(MadEvent_calls='15361'),
                        dict(corrections='QED'),dict(spin_factor='2')):
            with self.subTest(summary=changes),self.assertRaises(ValueError):
                args=self.madfks_confirmation()
                args[3].update(changes)
                cov.confirm_madfks(*args)
        for which in (2,4):
            with self.subTest(missing_order=which),self.assertRaises(ValueError):
                args=self.madfks_confirmation()
                args[which].pop()
                cov.confirm_madfks(*args)
        args=self.madfks_confirmation()
        args[0][cov.identity('e d -> e d')]['point']='review'
        with self.assertRaises(ValueError):
            cov.confirm_madfks(*args)

    def test_interference_resampling(self):
        name='h Ne -> Z Ne'
        initial=dict(process=name,status='RATE_REVIEW',ch_pb='2',ch_error_pb='.2',ch_calls=100,
                     me_pb='1',me_error_pb='.3',me_calls=150,max_point_relative='1e-13',
                     madloop_16_pb='1',madloop_8_pb='.999')
        items=item(name,'other crossing')
        cov.add_finite(items,[initial],extra=True)
        second=dict(initial,status='PASS',ch_pb='1.1',ch_error_pb='.1',ch_calls=300,
                    me_error_pb='.1',me_calls=350,ch_common_pull='1',me_pull='0')
        for change in [dict(ch_calls=50),dict(madloop_16_pb='1.4'),dict(ch_common_pull='8')]:
            with self.assertRaises(ValueError):
                cov.repeat_interference(items,[dict(second,**change)])
        cov.repeat_interference(items,[second])
        rec=items[cov.identity(name)]
        self.assertEqual((rec['CH_pb'],rec['CH_repeat_pb']),('2','1.1'))
        self.assertEqual(rec['integrated'],'compared')

    def test_annihilation_needs_the_correct_beams_and_radiators(self):
        name='e E -> A A'
        sample=dict(index=3,process=name,status='compared',angles=8,real_count=6,
                    max_virtual_over_born='2e-15',max_real_relative='2e-14',max_pole_over_born='0')
        for edits in [dict(index=0),dict(angles=0),dict(real_count=0),dict(max_real_relative='nan'),
                      dict(index=0,process="b B -> A A"),dict(process='A A -> e E')]:
            with self.subTest(edits=edits),self.assertRaises(ValueError):
                cov.annihilation_points(item(edits.get('process',name),'other crossing'),[dict(sample,**edits)])
        items=item(name,'other crossing')
        cov.annihilation_points(items,[sample])
        rec=items[cov.identity(name)]
        self.assertEqual((rec['point'],rec['integrated']),('pending','pending'))
        self.assertEqual(rec['point_notes'],cov.AWAITING_DIRECT)

    def test_recompute_native_confirmation(self):
        name='nl Nl -> A A'
        initial=dict(process=name,status='RATE_REVIEW',ch_pb='1',ch_error_pb='.02',ch_calls=100,
                     me_pb='1',me_error_pb='.02',me_calls=150,max_point_relative='1e-13',
                     madloop_16_pb='1',native_pb='.5',native_error_pb='.1',native_calls=200)
        follow=dict(process=name,status='FOLLOWUP_AGREES',initial_status='RATE_REVIEW',
                    initial_pb='.5',initial_error_pb='.1',initial_calls=200,follow_pb='1',
                    follow_error_pb='.01',follow_calls=600,madloop_16_pb='1',follow_pull=0,ch_pull=0,me_pull=0)
        items=item(name,'other crossing')
        cov.add_finite(items,[initial],extra=True)
        for change in [dict(follow_pb='.7'),dict(madloop_16_pb='1.4'),dict(ch_pull='1')]:
            with self.assertRaises(ValueError):
                cov.review_repeat(items,[dict(follow,**change)],native=True)
        cov.review_repeat(items,[follow],native=True)
        rec=items[cov.identity(name)]
        self.assertEqual((rec['native_pb'],rec['confirm_pb']),('.5','1'))
        self.assertEqual(rec['integrated'],'compared')

    def test_antineutrino_transfer_needs_every_signed_spin(self):
        for name in ('Ne m -> Ne m', 'Ne E -> Ne E', 'Nm b -> Nm b'):
            row=dict(process=name,status='compared',fixed_spin_count=16,average_count=4,
                     max_scaled_error=4e-14)
            for count in (0,15,17):
                with self.subTest(name=name,count=count),self.assertRaises(ValueError):
                    cov.transfer_points(item(name,'other crossing'),[dict(row,signed_count=count)])
            rows=item(name,'other crossing')
            cov.transfer_points(rows,[dict(row,signed_count=16)])
            record=rows[cov.identity(name)]
            self.assertEqual((record['signed_count'],record['integrated']),(16,'pending'))

    def test_require_both_transfer_beams_and_spins(self):
        name='ne m -> ne m'
        row=dict(process=name,status='compared',fixed_spin_count=16,average_count=4,
                 signed_count=16,max_scaled_error=2e-15)
        for change in [dict(average_count=3),dict(signed_count=0),dict(fixed_spin_count=15),
                       dict(process='ne M -> ne m'),dict(max_scaled_error=1e-6)]:
            with self.assertRaises(ValueError):
                cov.transfer_points(item(change.get("process",name),'other crossing'),[dict(row,**change)])
        rows=item(name,'other crossing')
        cov.transfer_points(rows,[row])
        self.assertEqual(rows[cov.identity(name)]['integrated'],'pending')
        with self.assertRaises(ValueError):
            cov.transfer_points(rows,[row])

    def test_induced_grid_is_not_an_integral(self):
        name='A A -> G G'
        r=dict(process=name,job=17,status='POINTS_AGREE',points=24,max_point_relative=1e-11,
               max_single=0,max_double=0,stability_codes='2123,3877',CTModeRun=4)
        for change in [dict(points=23),dict(max_point_relative=1e-6),dict(stability_codes='2423')]:
            with self.assertRaises(ValueError):
                cov.induced_probes(item(name,'other crossing'),[dict(r,**change)])
        rows=item(name,'other crossing')
        cov.induced_probes(rows,[r])
        record=rows[cov.identity(name)]
        self.assertEqual((record['point'],record['integrated']),('compared','pending'))

    def test_beam_replay_preserves_raw_evidence_and_rates(self):
        name='A A -> G G'
        r=dict(process=name,job='point-1',status='POINT_REVIEW',points=24,
               max_point_relative=3e-7,max_single=0,max_double=0,
               stability_codes='120',CTModeRun=4)
        items=item(name,'other crossing')
        cov.induced_probes(items,[r])
        d=items[cov.identity(name)]
        self.assertEqual(d['point'],'review')
        replay=dict(r,job='nullcheck-3',raw_job=r['job'],raw_CTModeRun=4,
                    raw_max_point_relative=r['max_point_relative'],max_host_change=1e-14)
        cov.induced_replay(items,[replay],'null')
        self.assertEqual(d['point'],'review')
        final=dict(replay,job='beamcheck-4',status='REPLAY_AGREES',max_point_relative=1e-15)
        cov.induced_replay(items,[final],'beam')
        self.assertEqual((d['point'],d['integrated']),('compared','pending'))
        self.assertEqual((d['probe_error'],d['probe_status']),(3e-7,'POINT_REVIEW'))
        self.assertEqual(d['probe_null_status'],'POINT_REVIEW')
        self.assertEqual(d['probe_beam_error'],1e-15)
        self.assertEqual(d['point_resolution'],'beam replay')
        with self.assertRaises(ValueError):
            cov.induced_replay(items,[final],'beam')
        for change in (dict(raw_job='other'),dict(points=23),dict(max_host_change=1e-6),
                       dict(max_single='nan'),dict(raw_max_point_relative=0),dict(CTModeRun=-1),
                       dict(stability_codes='420'),dict(max_point_relative=1e-5)):
            bad=item(name,'other crossing')
            cov.induced_probes(bad,[r])
            with self.subTest(change=change), self.assertRaises(ValueError):
                cov.induced_replay(bad,[dict(final,**change)],'beam')
        with self.assertRaises(ValueError):
            cov.induced_replay(item(name,'other crossing'),[final],'beam')

    def test_precision_replay_does_not_erase_a_separate_review(self):
        name='Z Z -> A A'
        raw=dict(process=name,job='point-1',status='POINT_REVIEW',points=24,
                 max_point_relative=2e-7,max_single=0,max_double=0,
                 stability_codes='211',CTModeRun=-1)
        fixed=dict(raw,job='point-2',raw_job='point-1',raw_CTModeRun=-1,CTModeRun=4,
                   raw_max_point_relative=2e-7,max_host_change=0.,max_point_relative=1e-14,
                   stability_codes='120',status='REPLAY_AGREES')
        for prior in ('pending','review'):
            items=item(name,'other crossing')
            d=items[cov.identity(name)]
            d['point']=prior
            cov.induced_probes(items,[raw])
            cov.induced_replay(items,[fixed],'precision')
            self.assertEqual(d['point'],'review' if prior=='review' else 'compared')
            self.assertEqual(d['probe_precision'],-1)
            self.assertEqual(d['probe_precision_mode'],4)
        items=item(name,'other crossing')
        cov.induced_probes(items,[raw])
        with self.assertRaises(ValueError):
            cov.induced_replay(items,[dict(fixed,CTModeRun=-1)],'precision')

    def test_beam_repeat_follows_fixed_precision(self):
        name='A Z -> G G'
        raw=dict(process=name,job='point-1',status='POINT_REVIEW',points=24,
                 max_point_relative=5e-6,max_single=0,max_double=0,
                 stability_codes='211',CTModeRun=-1)
        fixed=dict(raw,job='point-2',raw_job='point-1',raw_CTModeRun=-1,CTModeRun=4,
                   raw_max_point_relative=5e-6,max_host_change=0.,max_point_relative=4e-7,
                   stability_codes='120')
        beam=dict(fixed,job='beamcheck-3',raw_job='point-2',raw_CTModeRun=4,
                  raw_max_point_relative=4e-7,max_point_relative=4e-10,status='REPLAY_AGREES')
        def audited():
            rows=item(name,'other crossing')
            cov.induced_probes(rows,[raw])
            cov.induced_replay(rows,[fixed],'precision')
            return rows
        rows=audited()
        cov.induced_replay(rows,[beam],'precision_beam')
        d=rows[cov.identity(name)]
        self.assertEqual((d['point'],d['integrated']),('compared','pending'))
        self.assertEqual((d['probe_error'],d['probe_precision_error'],
                          d['probe_precision_beam_error']),(5e-6,4e-7,4e-10))
        for change in (dict(raw_job='point-1'),dict(raw_max_point_relative=5e-6),
                       dict(raw_CTModeRun=-1),dict(CTModeRun=-1),dict(max_host_change=9e-9)):
            with self.assertRaises(ValueError):
                cov.induced_replay(audited(),[dict(beam,**change)],'precision_beam')

    def test_charged_transfer_checks_both_spin_pairs(self):
        name='E u -> E u'
        r=dict(process=name,status='compared',fixed_spin_count=64,average_count=4,
               signed_count=64,max_scaled_error=1e-10)
        for change in [dict(signed_count=16),dict(fixed_spin_count=16)]:
            with self.assertRaises(ValueError):
                cov.transfer_points(item(name,'other crossing'),[dict(r,**change)])
        rows=item(name,'other crossing')
        cov.transfer_points(rows,[r])
        self.assertEqual(rows[cov.identity(name)]['point'],'compared')

    def test_quark_lepton_counts_both_beam_spins_and_active_neutrinos(self):
        for name,spins in [('u U -> e E',64),('b B -> nl Nl',16)]:
            r=dict(process=name,status='compared',fixed_spin_count=spins,average_count=4,
                   max_scaled_error=1e-14)
            for change in [dict(fixed_spin_count=spins//2),dict(average_count=1),
                           dict(max_scaled_error='inf')]:
                with self.assertRaises(ValueError):
                    cov.quark_lepton_points(item(name,'other crossing'),[dict(r,**change)])
            rows=item(name,'other crossing')
            cov.quark_lepton_points(rows,[r])
            self.assertEqual(rows[cov.identity(name)]['point'],'compared')
            with self.assertRaises(ValueError):
                cov.quark_lepton_points(rows,[r])

    def test_quark_gluon_transfers_require_full_polarizations(self):
        for name,spins in [('G b -> W- t',96),('h U -> G U',32),('u U -> G G',64)]:
            r=dict(process=name,status='compared',fixed_spin_count=spins,average_count=4,
                   max_scaled_error=1e-14)
            for change in [dict(fixed_spin_count=spins-1),dict(average_count=0),
                           dict(max_scaled_error='nan')]:
                with self.assertRaises(ValueError):
                    cov.gluon_points(item(name,'other crossing'),[dict(r,**change)])
            rows=item(name,'other crossing')
            cov.gluon_points(rows,[r])
            self.assertEqual(rows[cov.identity(name)]['point'],'compared')
            with self.assertRaises(ValueError):
                cov.gluon_points(rows,[r])

    def test_compton_requires_longitudinal_states_and_each_beam(self):
        for name,spins in [('A e -> Z e',96),('h U -> h U',16),('Z t -> Z t',144),
                           ('W+ e -> A ne',48), ('A ne -> W+ e',48),
                           ('W- Ne -> W- Ne',36),('h d -> W- u',48)]:
            r=dict(process=name,status='compared',fixed_spin_count=spins,average_count=4,
                   max_scaled_error=1e-14)
            for change in [dict(fixed_spin_count=spins-1),dict(average_count=0),
                           dict(max_scaled_error='nan')]:
                with self.assertRaises(ValueError):
                    cov.compton_points(item(name,'other crossing'),[dict(r,**change)])
            rows=item(name,'other crossing')
            cov.compton_points(rows,[r])
            self.assertEqual(rows[cov.identity(name)]['point'],'compared')
            with self.assertRaises(ValueError):
                cov.compton_points(rows,[r])

    def test_weak_transfer_counts_the_physical_helicities_and_daughters(self):
        for name,spins,signed in [('ne m -> e nm',16,16),('ne b -> e t',32,32),
                                  ('u s -> d c',64,384)]:
            r=dict(process=name,status='compared',fixed_spin_count=spins,
                   average_count=4,signed_count=signed,max_scaled_error=1e-12)
            rows=item(name,'other crossing')
            cov.transfer_points(rows,[r])
            self.assertEqual(rows[cov.identity(name)]['point'],'compared')
            wrong=name.rsplit(' ',1)[0]+' z'
            for change in [dict(signed_count=signed-1),dict(process=wrong),dict(average_count=1)]:
                with self.assertRaises(ValueError):
                    cov.transfer_points(item(change.get('process',name),'other crossing'),[dict(r,**change)])

    def test_quark_transfer_needs_both_colors_and_three_signed_orders(self):
        name='u S -> u S'
        r=dict(process=name,status='compared',fixed_spin_count=64,average_count=4,
               signed_count=384,max_scaled_error=1e-12)
        for change in [dict(signed_count=64),dict(max_scaled_error=1e-9)]:
            with self.assertRaises(ValueError):
                cov.transfer_points(item(name,'other crossing'),[dict(r,**change)])
        rows=item(name,'other crossing')
        cov.transfer_points(rows,[r])
        self.assertEqual(rows[cov.identity(name)]['point'],'compared')

    def test_neutral_transfer_needs_same_legs_and_complete_grid(self):
        name='A Z -> A Z'
        r=dict(process=name,index='AZAZ',host_job='angle',grid_job='reference',points=24,
               status='POINTS_AGREE',max_point_relative='1e-10')
        for change in [dict(index='AAZZ'),dict(points=23),dict(max_point_relative='nan')]:
            with self.assertRaises(ValueError):
                cov.neutral_probes(item(name,'other crossing'),[dict(r,**change)])
        rows=item(name,'other crossing')
        cov.neutral_probes(rows,[r])
        rec=rows[cov.identity(name)]
        self.assertEqual((rec['point'],rec['integrated']),('compared','pending'))

    def test_zero_has_no_rate(self):
        name='A A -> A h'
        probe=dict(process=name,status='ZERO_CHECK',max_square_diff='1e-37')
        items=item(name,'zero')
        cov.add_finite(items,[probe])
        self.assertEqual(items[cov.identity(name)]['integrated'],'inapplicable')
        with self.assertRaises(ValueError):
            cov.add_finite(items,[probe])
        with self.assertRaises(ValueError):
            cov.add_finite(item(name,'zero'),[dict(probe,max_square_diff='1e-12')])
        with self.assertRaises(ValueError):
            cov.add_finite(item('A A -> Z h','finite'),[dict(probe,process='A A -> Z h')])


if __name__=='__main__':
    unittest.main()
