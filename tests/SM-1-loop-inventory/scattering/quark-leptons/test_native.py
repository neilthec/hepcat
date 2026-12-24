"""Independent native Drell-Yan veto inventory and beam normalization."""
from collections import Counter
import unittest

from native_rate import CASES,TASKS,request,variation


class QuarkLeptonRates(unittest.TestCase):
    def test_catalogue(self):
        self.assertEqual(len(set(CASES)),36)
        self.assertEqual(Counter(k for _,k in TASKS),{'QED':36,'QCD':36})
        for i,(legs,order) in enumerate(TASKS):
            req = request(i)
            q,qbar,f,fbar = legs
            self.assertEqual((qbar,fbar),(q.upper(),f.capitalize()))
            self.assertEqual(req.factor,1)
            self.assertEqual(req.keep_born,order=='QED')
            self.assertEqual(req.sectors,4 if order=='QED' and not f.startswith('n') else 2)
            self.assertIsNotNone(req.beam_map)
            self.assertIn('QED=2 QCD=0 ['+order+']',req.command)

    def test_slots(self):
        for first in (3,4):
            src = variation(('t','T','ne','Ne'),'QCD',first)
            self.assertIn('colors=3,divisor=36',src)
            self.assertIn(f'p(1:3,{first})',src)
            self.assertIn(f'p(0,{first})',src)
        with self.assertRaises(ValueError):
            variation(('t','T','ne','Nm'),'QED')


if __name__=='__main__':
    unittest.main()
