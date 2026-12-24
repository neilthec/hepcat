"""Enumeration and independent native bookkeeping for charged transfers."""
from collections import Counter
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from weak_channels import DOUBLETS
from weak_rate import Request,CASES,TASKS,variation


class Transfers(unittest.TestCase):
    def test_weak_inventory(self):
        charges = dict.fromkeys(('ne','nm','nl'),0)
        charges.update(e=-3,m=-3,l=-3,u=2,c=2,t=2,d=-1,s=-1,b=-1)
        def charge(f):
            return charges[f.lower()]*(1 if f[0].islower() else -1)
        idx = {f:n for n,pair in enumerate(DOUBLETS) for f in pair}
        self.assertEqual(len(CASES),120)
        self.assertEqual(len(set(CASES)),120)
        kinds = Counter()
        for a,b,c,d in CASES:
            self.assertEqual(charge(a)+charge(b),charge(c)+charge(d))
            self.assertEqual(abs(charge(a)-charge(c)),3)
            self.assertLess(idx[a.lower()],idx[b.lower()])
            for x,y in [(a,c),(b,d)]:
                self.assertEqual(idx[x.lower()],idx[y.lower()])
                self.assertEqual(x[0].islower(),y[0].islower())
            kinds[(idx[a.lower()]>=3)+(idx[b.lower()]>=3)] += 1
        self.assertEqual(kinds,{0:24,1:72,2:24})

    def test_weights(self):
        self.assertEqual(Counter(order for legs,order in TASKS),{'QED':120,'QCD':96})
        born = Counter()
        for i,(legs,order) in enumerate(TASKS):
            req = Request(i)
            born[legs] += req.keep_born
            self.assertEqual(req.factor,2**sum(x.lower().startswith('n') for x in legs[:2]))
            self.assertEqual(req.sectors,sum(f.lower() in 'udcstb' if order=='QCD'
                                             else not f.lower().startswith('n') for f in legs))
            self.assertEqual(req.beam_map is None,
                             all(x.lower().startswith('n') for x in legs[:2]))
        self.assertEqual(born,dict.fromkeys(CASES,1))
        with self.assertRaises(ValueError):
            variation(CASES[0],'QCD')
        with self.assertRaises(ValueError):
            variation(('ne','m','ne','m'),'QED')


if __name__=='__main__':
    unittest.main()
