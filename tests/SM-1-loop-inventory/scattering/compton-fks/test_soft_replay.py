from pathlib import Path
import tempfile
import unittest

from soft_replay import verify


class SoftReplay(unittest.TestCase):
    def test_accept_only_same_seed_and_complete_replay(self):
        orig = """with seed 65
 Failures: 1 0 1
Sum of all orders: Soft test  1 PASSED. Fraction of failures: 0.01
 Failures: 0 0 0
Sum of all orders: Collinear test  1 PASSED. Fraction of failures: 0.00
"""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            proc = root/'SubProcesses/P0_test'
            proc.mkdir(parents=True)
            (root/'test_ME_input.txt').write_text('2 -2 -2 100 100 0')
            (proc/'test_ME.log').write_text(orig)
            dest = root/'control'
            dest.mkdir()
            (dest/'baseline.log').write_text(orig)
            f = dest/'stable.log'
            stable = orig.replace('1 0 1','0 0 0').replace('0.01','0.00')
            f.write_text(stable)
            self.assertEqual(verify(root,dest)['status'],'resolved')
            self.assertEqual(verify(root,dest)['trials'],200)
            self.assertEqual(verify(root,dest)['raw_misses'],1)
            for malformed in [stable.replace('65','66'),stable.split('Collinear')[0],
                              stable.replace('test  1','test  2'),stable.replace('0 0 0','0 0')]:
                f.write_text(malformed)
                with self.assertRaises(ValueError):
                    verify(root,dest)
            for failed in [stable.replace('0 0 0','0 1 0'),orig,stable.replace('PASSED','FAILED')]:
                f.write_text(failed)
                self.assertEqual(verify(root,dest)['status'],'review')


if __name__=='__main__':
    unittest.main()
