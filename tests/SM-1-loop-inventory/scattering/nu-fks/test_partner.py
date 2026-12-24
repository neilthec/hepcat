"""Check the separate charged-partner transfer driver and both W currents."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
import partner
import transfer
import current_ct


class PartnerTransfer(unittest.TestCase):
    def test_separate_catalog(self):
        distinct = set(transfer.channels())
        partners = list(partner.channels())
        self.assertEqual(len(distinct),96)
        self.assertEqual(len(set(partners)),12)
        self.assertFalse(distinct.intersection(partners))
        self.assertEqual(len(transfer.TASKS),168)
        self.assertEqual(partner.TASKS,[(legs,'QED') for legs in partners])
        for i,legs in enumerate(partners):
            r = transfer.Request(i,partner.TASKS,partner.shift)
            self.assertEqual(legs,r.legs)
            self.assertEqual(legs[0][1],legs[1].lower())
            self.assertEqual(r.factor,2)
            self.assertTrue(r.keep_born)
            self.assertEqual(r.sectors,2)
            self.assertEqual(r.command,transfer.fks.command(legs,'QED'))

    def test_common_variations_and_exchange_channel(self):
        def param(text,key):
            return text.split(key+'(2)=(/',1)[1].split('/)',1)[0].split()
        for f in 'eml':
            n = 'n'+f
            annihilation = current_ct.routine('exchange',(n,n.capitalize(),f,f.upper()),'QED')
            same = partner.shift(n,f,'QED')
            opposite = partner.shift(n,f.upper(),'QED')
            self.assertIn('q=m2+merge(u1,s1,.true.)',same)
            self.assertEqual(same.replace('.true.','.false.'),opposite)
            self.assertEqual(opposite,partner.shift(n.capitalize(),f,'QED'))
            for old,new in [('wvec','dvl'),('wup','dvr'),('dw','dw'),('dt','dt')]:
                self.assertEqual(param(annihilation,old),param(same,new))
        for args in [('ne','M','QED'), ('Ne','e','QCD'), ('nl','t','QED')]:
            with self.assertRaises(ValueError):
                partner.shift(*args)


if __name__=='__main__':
    unittest.main()
