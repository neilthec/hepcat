"""Exercise independent native cuts, beam spins and crossed neutral currents."""
from collections import Counter
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
import transfer


class NativeNeutrino(unittest.TestCase):
    def test_requests(self):
        reqs = [transfer.Request(i) for i in range(len(transfer.TASKS))]
        self.assertEqual(len(reqs),168)
        self.assertEqual(len({(q.name,q.order) for q in reqs}),168)
        self.assertEqual(Counter(q.order for q in reqs),Counter(QED=96,QCD=72))
        self.assertEqual(Counter(q.name for q in reqs if q.keep_born),
                         Counter({q.name:1 for q in reqs}))
        for q in reqs:
            a,b,c,d = q.legs
            self.assertEqual((a,b),(c,d))
            self.assertNotEqual(a[1],b.lower())
            self.assertEqual(q.factor,2)
            self.assertEqual(q.sectors,2)
            self.assertTrue(q.beam_map is not None)
            self.assertEqual(q.command,transfer.fks.command(q.legs,q.order))

    def test_chiral_conjugation(self):
        for f,order in [('m','QED'),('d','QED'),('t','QCD')]:
            same = transfer.shift('ne',f,order)
            opposite = transfer.shift('ne',f.upper(),order)
            self.assertEqual(same,transfer.shift('Ne',f.upper(),order))
            self.assertEqual(opposite,transfer.shift('Ne',f,order))
            self.assertNotEqual(same,opposite)
            self.assertEqual(same.replace('.true.','.false.'),opposite)
            self.assertNotIn('@',same)
        for args in [('ne','E','QED'),('Nm','m','QED'),('nl','e','QCD'),('nl','l','QED')]:
            with self.assertRaises(ValueError):
                transfer.shift(*args)

    def test_native_daughter_order_and_beam_average(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            p = root/'SubProcesses/P0_transfer'
            v = p/'V0_transfer'
            v.mkdir(parents=True)
            for f,den in [('M',4),('u',12)]:
                name = transfer.fks.mg_name(f)
                process = f'C     Process: ve {name} > {name} ve '
                legs = ('ne',f,'ne',f)
                (p/'born.f').write_text(process+f'QED=2\n      DATA IDEN_VALUES /{den}, {den}/\n')
                (p/'matrix_1.f').write_text(process+'a QED=3\n')
                loop = v/'loop_matrix.f'
                loop.write_text(process+f'QED=4\n      DATA IDEN /{den}/\n')
                self.assertEqual(transfer.denominator(root,legs),(1,2,4,3))
                loop.write_text(process+'QED=4\n      DATA IDEN /2/\n')
                with self.assertRaises(ValueError):
                    transfer.denominator(root,legs)


if __name__=='__main__':
    unittest.main()
