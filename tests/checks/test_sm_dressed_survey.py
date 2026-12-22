"""Offline checks for the shared real-emission change of measurement."""
from pathlib import Path
from types import SimpleNamespace
import math
import runpy
import unittest


SURVEY = runpy.run_path(str(Path(__file__).resolve().parents[1] /
                            'SM-1-loop-inventory/dressed-survey.py'))


class DressedSurvey(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = SURVEY['inventory']()

    def setUp(self):
        self.row = next(r for r in self.rows if r['index'] == '0')
        self.args = SimpleNamespace(jet_radius=.6, seed=101007, draws=32768,
                                    resolved_jets=False, central_tags=False)
        self.record = SURVEY['settings'](self.args, self.row)
        # Synthetic integral with an exactly known combined uncertainty.
        mz = 80.385/math.sqrt(1-.474**2)
        params = dict(mz=mz, mw=80.385, mh=125., scale=mz, alpha=.31333**2/(4*math.pi),
                      alpha_s=1.117**2/(4*math.pi),
                      fermions=[172.5,4.2,1.3,.095,.00216,.00470,.0005,.105,1.777])
        self.inputs = dict(status='available', provider='boson_pair', model=params,
                           incoming_count=2, legs=['A','A','b','B'], masses=[0.,0.,4.2,4.2],
                           widths=0, pdf=False, radiation='massive subtraction', real_gluon=True,
                           energy_GeV=500., abs_cos_max=.8, maximum_radiated_fraction=.04,
                           dressed_veto=True, jet_radius=.6, qcd_only=False, tagged_jets=False,
                           transfer_guard=False, minimum_recoil_GeV=0., tag_pt_GeV=0.)
        self.record.update(inputs=self.inputs, increment_pb=2., increment_error_pb=.3)

    def test_negatives_first(self):
        self.assertEqual(len(self.rows), 135)
        self.assertEqual([float(r['mg_pb']) < 0 for r in self.rows],
                         [True]*109 + [False]*26)

    def test_conjugate_pairs(self):
        rows = [dict(r, increment_pb=2., increment_error_pb=.5) for r in self.rows]
        pulls = list(SURVEY['conjugate_pulls'](rows))
        self.assertEqual(len(pulls), 21)
        self.assertEqual(max(p for p, _, _ in pulls), 0.)
        next(r for r in rows if r['index'] == '111')['increment_pb'] += 1
        pull, i, j = max(SURVEY['conjugate_pulls'](rows))
        self.assertEqual((i,j), ('93','111'))
        self.assertAlmostEqual(pull, math.sqrt(2))

    def test_same_increment_added_once(self):
        row = dict(self.row, mg_pb='-1', mg_error_pb='.4')
        result = SURVEY['combine'](self.args, row, self.record)
        self.assertEqual(result['mg_plus_spinas_pb'], 1.)
        self.assertEqual(result['mg_plus_spinas_error_pb'], .5)
        for host in SURVEY['HOSTS']:
            self.assertAlmostEqual(result[host+'_plus_spinas_pb']-result[host+'_veto_pb'], 2.)

    def test_resolved_settings(self):
        self.args.resolved_jets = True
        with self.assertRaises(ValueError):
            SURVEY['combine'](self.args, self.row, self.record)
        self.inputs.update(resolved_jets=True, dressed_veto=False, tag_pt_GeV=40.)
        SURVEY['combine'](self.args, self.row, self.record)
        self.args.central_tags = True
        with self.assertRaises(ValueError):
            SURVEY['combine'](self.args, self.row, self.record)
        self.inputs.update(central_tags=True)
        SURVEY['combine'](self.args, self.row, self.record)
        self.inputs.update(tag_pt_GeV=20.)
        with self.assertRaises(ValueError):
            SURVEY['combine'](self.args, self.row, self.record)

    def test_incoming_quark_protection(self):
        self.args.resolved_jets = True
        row = next(r for r in self.rows if r['index'] == '61')
        self.inputs.update(legs=['u','U','b','B'], provider='quark_pair',
                           masses=[.00216,.00216,4.2,4.2], resolved_jets=True,
                           dressed_veto=False, tag_pt_GeV=40., minimum_recoil_GeV=137.5)
        with self.assertRaises(ValueError):
            SURVEY['check_inputs'](self.inputs, row, self.args)
        self.inputs.update(transfer_guard=True)
        SURVEY['check_inputs'](self.inputs, row, self.args)
        self.inputs.update(minimum_recoil_GeV=0.)
        with self.assertRaises(ValueError):
            SURVEY['check_inputs'](self.inputs, row, self.args)

    def test_mismatches(self):
        for changes in [dict(seed=0),dict(draws=1000),dict(index=1),dict(baseline_sha256=''),
                        dict(increment_pb=float('nan')),dict(increment_pb=-1.),
                        dict(increment_error_pb=0.)]:
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                SURVEY['combine'](self.args, self.row, {**self.record, **changes})
        for changes in [dict(maximum_radiated_fraction=.05),dict(jet_radius=.7),
                        dict(qcd_only=True),dict(transfer_guard=True),
                        dict(energy_GeV=400.),dict(masses=[0.,0.,4.,4.]),
                        dict(legs=['A','A','B','b']),dict(pdf=True)]:
            record = dict(self.record, inputs={**self.inputs, **changes})
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                SURVEY['combine'](self.args, self.row, record)
