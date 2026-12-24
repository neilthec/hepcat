from pathlib import Path
import tempfile
import unittest

from soft_replay import audit, cases, vector_pairs, verify
import vector_soft
import real_control


class SoftReplay(unittest.TestCase):
    def test_real_draws_are_identical_and_complete(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            table = ''.join(f'HC_REAL Soft 1 {n} {n}'+23*' 1.0'+'\n' for n in range(1,101))
            (root/'baseline.log').write_text(table)
            stable = root/'stable.log'
            # Report a large counterexample as measured, without
            # changing the native test computation or censoring it.
            stable.write_text(table.replace('Soft 1 1 1 ','Soft 1 1 2 '))
            result = real_control.compare(root,[('Soft','1')])
            self.assertEqual(result['trials'],100)
            self.assertEqual(result['maximum'],.5)
            self.assertEqual(result['median'],0)
            for text in (table.replace('1.0','1.1',1), table.replace('1.0','NaN',1),
                         table[table.index('\n'):], table+table.splitlines()[0]):
                stable.write_text(text)
                with self.assertRaises(ValueError):
                    real_control.compare(root,[('Soft','1')])

    def test_identifies_misses_in_only_one_split_order(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            sub = root/'7/5/ref5/SubProcesses/P0_test'
            sub.mkdir(parents=True)
            rates = root/'orders.tsv'
            rates.write_text('run\tindex\tprocess\torder\tsoft_failure_fractions\n'
                             '7\t5\tu D -> u D\tQED QCD\t0.00\n')
            (sub/'test_ME.log').write_text('with seed 8\n Failures: 0 0 1\n'
                                          'Sum of all orders: Soft test 1 PASSED.\n')
            self.assertEqual(list(cases(rates,root)),[])
            self.assertEqual(len(list(cases(rates,root,True))),1)
            rates.write_text(rates.read_text().replace('0.00','0.01'))
            with self.assertRaises(ValueError):
                list(cases(rates,root,True))

    def test_pairs_are_independent_of_failed_sector(self):
        self.assertEqual(vector_pairs('W+ Z -> ne E','QED'),(1,False))
        self.assertEqual(vector_pairs('W+ W- -> W+ W-','QED'),(4,False))
        self.assertEqual(vector_pairs('W+ d -> A u','QED'),(2,False))
        self.assertEqual(vector_pairs('G G -> u U','QCD'),(2,True))
        self.assertEqual(vector_pairs('G G -> G G','QCD'),(9,True))
        self.assertEqual(vector_pairs('G u -> G u','QCD'),(3,True))
        self.assertEqual(vector_pairs('u U -> G G','QCD'),(3,True))
        self.assertEqual(vector_pairs('u D -> u D','QED QCD'),(0,False))
        with self.assertRaises(ValueError):
            vector_pairs('W+ G -> u D','QED QCD')

    def test_complementary_pole_uses_same_pair_and_sign(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            proc = root/'SubProcesses/P0_test'
            src = root/'Source/DHELAS'
            proc.mkdir(parents=True)
            src.mkdir(parents=True)
            path = proc/'matrix_1.f'
            text = ''
            for i,m in enumerate(['MDL_MW','MDL_MW','MDL_MZ','MDL_MZ','ZERO'],1):
                sign = '-' if i<3 else '+'
                text += f'      CALL VXXXXX(P(0,{i}),{m},NHEL({i}),{sign}1*IC({i}),W(1,{i}))\n'
            for name in ['VVV1P0_2','VVS1_3','VVVV2P0_1']:
                n = name[-1]
                (src/(name+'.f')).write_text(
                    f'      SUBROUTINE {name}(A,B)\n      IMPLICIT NONE\n'
                    f'      DENOM = COUP/(S-M{n}*(M{n} -CI*W{n}))\n      END\n')
                legs = 'W(1,2),W(1,3),W(1,4)' if name.startswith('VVVV') else 'W(1,5),W(1,1)'
                text += f'      CALL {name}({legs},GC_1,MDL_MW,ZERO,W(1,6))\n'
            path.write_text(text)
            vector_soft.stable(root,1)
            vector_soft.verify(root,1,False)
            self.assertEqual(path.read_text().count('P(0,1),P(0,5),-1D0)'),3)
            path.write_text(text.replace('W(1,2),W(1,3),W(1,4)','W(1,1),W(1,3),W(1,4)'))
            with self.assertRaises(ValueError):
                vector_soft.stable(root,1)

    def test_complementary_gluon_pairs(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            proc = root/'SubProcesses/P0_test'
            src = root/'Source/DHELAS'
            proc.mkdir(parents=True)
            src.mkdir(parents=True)
            text = ''
            for i in range(1,6):
                sign = '-' if i<3 else '+'
                text += f'      CALL VXXXXX(P(0,{i}),ZERO,NHEL({i}),{sign}1*IC({i}),W(1,{i}))\n'
            for name,combos in [('VVV1P0_1',[(1,5),(4,5)]),
                                ('VVVV1P0_1',[(2,3,4),(1,2,3),(3,4,5)])]:
                (src/(name+'.f')).write_text(
                    f'      SUBROUTINE {name}(A,B)\n      IMPLICIT NONE\n'
                    '      DENOM = COUP/(S-M1*(M1 -CI*W1))\n      END\n')
                for combo in combos:
                    legs = ','.join(f'W(1,{i})' for i in combo)
                    text += f'      CALL {name}({legs},GC_1,ZERO,ZERO,W(1,6))\n'
            path = proc/'matrix_1.f'
            path.write_text(text)
            vector_soft.stable(root,2,True,all_gluon_pairs=True)
            vector_soft.verify(root,2,True)
            saved = path.read_text()
            self.assertEqual(saved.count('P(0,1),P(0,5),-1D0)'),2)
            self.assertEqual(saved.count('P(0,4),P(0,5),+1D0)'),2)
            self.assertIn('CALL VVVV1P0_1(W(1,3),W(1,4),W(1,5)',saved)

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
            follow = root/'further'
            follow.mkdir()
            (follow/'baseline.log').write_text(orig)
            (follow/'stable.log').write_text(stable)
            f.write_text(orig)
            result = audit(root,dest,1,False,False,follow)
            self.assertEqual(result['status'],'resolved')
            self.assertEqual(result['prior_status'],'review')
            self.assertEqual(result['prior_replay_misses'],1)
            self.assertEqual(result['replay_misses'],0)
            f.write_text(orig.replace('65','66'))
            self.assertEqual(audit(root,dest,1,False,False,follow)['status'],'unverified')
            f.write_text(orig)
            (follow/'baseline.log').write_text(stable)
            self.assertEqual(audit(root,dest,1,False,False,follow)['status'],'unverified')


if __name__=='__main__':
    unittest.main()
