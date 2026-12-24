"""A public export is neither a point comparison nor an integrated rate."""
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

    def test_inclusive_quarks_need_both_orders(self):
        name="ne Ne -> b B"
        items=item(name,"inclusive")
        row=dict(self.rate,process=name,corrections="QED")
        with self.assertRaises(ValueError):
            cov.add_fks(items,[row])
        cov.add_fks(items,[dict(row,corrections="QCD+QED")])
        self.assertEqual(items[cov.identity(name)]["integrated"],"compared")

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
        self.assertEqual(d['CH_repeat_pb'],'8')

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
        self.assertEqual((rec['point'],rec['integrated']),('compared','pending'))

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
