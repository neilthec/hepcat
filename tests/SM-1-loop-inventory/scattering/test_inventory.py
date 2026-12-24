"""Regression checks for crossing identity and the distinction between points and hosts."""
import unittest

from host_routes import resolve, order

from inventory import crossed, describe, key, scattering_requests


class Crossings(unittest.TestCase):
    def setUp(self):
        self.families = [dict(family='A A E e', role='tree-present', open_scatterings='4')]
        self.rows = [
            dict(family='A A E e', incoming_indices=i, incoming=a, outgoing=b)
            for i, a, b in [('12', 'A A', 'e E'), ('13', 'A E', 'A E'),
                            ('14', 'A e', 'A e'), ('34', 'E e', 'A A')]
        ]

    def test_fermion_and_vector_conjugation(self):
        ordered = ('W+', 'G', 'B', 't')
        self.assertEqual(crossed(ordered), ('W+', 'G', 'b', 'T'))
        self.assertEqual(crossed(crossed(ordered)), ordered)
        self.assertEqual(crossed(('e', 'E', 'W-', 'W+')), ('e', 'E', 'W+', 'W-'))

    def test_public_routes(self):
        request = dict(all_incoming='e E A A', process='e E -> A A',
                       initial_pair='available', host_status='different-crossing')
        route = resolve(request, None, None, None)
        self.assertEqual(route['export_option'], '--require-crossing')
        self.assertEqual(route['host_option'], '')
        with self.assertRaisesRegex(ValueError, 'Physical label'):
            resolve(dict(request, process='A A -> e E'), None, None, None)
        control = dict(request, initial_pair='unavailable', host_status='unavailable', reason='')
        with self.assertRaisesRegex(ValueError, 'Missing reason'):
            resolve(control, None, None, None)

    def test_physical_host_reordering(self):
        data = dict(legs=['A', 'A', 'e', 'E'], provider='boson_pair', incoming_count=2,
                    masses=[0, 0, .00051, .00051], status='available',
                    radiation='massive subtraction', outgoing_charge_thirds=[0, 0, -3, 3])
        self.assertEqual(order(data, ['e','E','A','A'])['legs'], ['e','E','A','A'])
        with self.assertRaises(ValueError):
            order(data, ['A','E','A','E'])
        finite = dict(legs=['G','G','Z','h'], provider='gluon_fusion', incoming_count=2,
                      status='available', weight='loop squared', masses=[0, 0, 91, 125])
        self.assertEqual(order(finite, ['Z','h','G','G'])['masses'], [91,125,0,0])

    def test_beam_order_and_inverse(self):
        result = list(scattering_requests(self.families, self.rows))
        self.assertEqual(result[3]['inverse'], result[0]['process'])
        self.assertEqual(result[3]['all_incoming'], 'E e A A')
        self.assertEqual(result[1]['inverse'], result[1]['process'])
        self.assertEqual(key('e E A A'.split()), key('E e A A'.split()))
        self.assertNotEqual(key('e E A A'.split()), key('A A E e'.split()))

    def test_incomplete_or_wrong_crossing_fails(self):
        bad = [self.rows[1:], self.rows + self.rows[:1],
               [dict(self.rows[1], outgoing='A e')] + self.rows[2:]]
        for rows in bad:
            with self.assertRaises(ValueError):
                list(scattering_requests(self.families, rows))

    def test_wrong_host_not_counted(self):
        request = list(scattering_requests(self.families, self.rows))[3]
        projection = dict(requested_all_incoming='E e A A', canonical_all_incoming='A A E e',
                          project='boson-pair')
        host = dict(status='available', legs=['A', 'A', 'e', 'E'],
                    incoming_count=2, provider='boson_pair', weight='NLO EW with radiation veto')
        result = describe(request, [projection], host)
        self.assertEqual(result['host_status'], 'different-crossing')
        self.assertEqual(result['exported_process'], 'A A -> e E')
        self.assertEqual(result['spinas_projects'], '')
        self.assertEqual(result['weight'], '')
        with self.assertRaises(ValueError):
            describe(request, [projection], dict(host, legs=['A', 'A', 'm', 'M']))

    def test_point_only_supplement(self):
        req = dict(all_incoming='E e W+ W-', role='tree-present')
        primary = dict(requested_all_incoming=req['all_incoming'],
                       canonical_all_incoming='W+ W- E e', project='boson-pair')
        extra = dict(requested_all_incoming=req['all_incoming'],
                     canonical_all_incoming='e E W+ W-', project='ww')
        host = dict(status='available', legs=['W+', 'W-', 'e', 'E'], incoming_count=2)
        result = describe(req, [primary, extra], host)
        self.assertEqual(result['spinas_projects'], 'ww')
        self.assertEqual(result['host_status'], 'different-crossing')
        self.assertEqual(result['provider'], '')

    def test_preserve_unavailable_reason(self):
        req = dict(all_incoming='A h h h', role='no-tree')
        data = dict(requested_all_incoming=req['all_incoming'],
                    canonical_all_incoming='A h h h', project='neutral-boson')
        host = dict(status='unavailable', reason='No event provider')
        result = describe(req, [data], host)
        self.assertEqual(result['host_status'], 'unavailable')
        self.assertEqual(result['reason'], host['reason'])


if __name__ == '__main__':
    unittest.main()
