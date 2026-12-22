"""Crossing and sign controls for the symbolic pole inventory."""
from decimal import localcontext
from pathlib import Path
import runpy
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parents[1] / 'SM-1-loop-inventory'
audit = runpy.run_path(str(HERE / 'check-angular-poles.py'))
catalog = audit['catalog']


class AngularAudit(unittest.TestCase):
    def test_crossing_and_angle_sign(self):
        # A massless exchange can connect the electron legs in elastic
        # scattering. The same four fields in annihilation have no such
        # exchange in either angular channel.
        forward = 'Plus[1,Times[-1,LoopCosTheta]]'
        backward = 'Plus[1,LoopCosTheta]'
        with localcontext() as ctx:
            ctx.prec = 55
            for order,allowed,rejected in [('e m E M',forward,backward),
                                           ('e m M E',backward,forward)]:
                audit['check'](order,allowed)
                with self.assertRaisesRegex(ValueError,'No model exchange'):
                    audit['check'](order,rejected)
            for base in (forward,backward):
                with self.assertRaisesRegex(ValueError,'No model exchange'):
                    audit['check']('e E M m',base)

    def test_read_constructor_order(self):
        key = 'ewpair.e.m.-+-+.loop'
        output = SimpleNamespace(stdout=key+'\te E M m \t[+-][+-][+-][+-]\n')
        with patch('subprocess.run',return_value=output) as run:
            driver = Path('build/hepcat-loop-formulas')
            orders = catalog['four_point_orders'](driver,'E M e m')
            self.assertEqual(orders[key],'e E M m')
            self.assertEqual(run.call_args.args[0],
                             [driver.with_name('hepcat-loop'),'models','E','M','e','m','--list'])

    def test_mass_rules_on_the_wrong_legs(self):
        expected = ['Me','Me','Mm','Mm']
        wrong = ['Me','Mm','Me','Mm']
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'sample.wl'
            for order in [expected,wrong]:
                rules = [f'ConstructiveDiagrams`Mass[{i}] -> HEPCATNative`Symbols`{m}'
                         for i,m in enumerate(order,1)]
                path.write_text('{{'+','.join(rules)+'},0}')
                if order == expected:
                    catalog['check_rules'](path,expected,ordered=True)
                else:
                    with self.assertRaisesRegex(ValueError,'mass rules'):
                        catalog['check_rules'](path,expected,ordered=True)


if __name__ == '__main__':
    unittest.main()
