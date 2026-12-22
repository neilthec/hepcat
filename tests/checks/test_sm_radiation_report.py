"""Exercise rejection paths with synthetic, explicitly artificial survey data."""
import csv
import json
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

TOOLS = runpy.run_path(str(Path(__file__).resolve().parents[1]/
                           'SM-1-loop-inventory/radiation-report.py'))


def table(path, columns, rows):
    with path.open('w', newline='') as f:
        w = csv.writer(f, delimiter=',' if path.suffix=='.csv' else '\t')
        w.writerow(columns.split())
        w.writerows(rows)


class RadiationReports(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.host = self.root/'reports/9/5'
        self.ref = self.root/'references/20/5'
        self.args = SimpleNamespace(max_pull=4, real_rtol=1e-7)
        self.data = dict(legs=['A','A','m','M'], status='available', incoming_count=2,
                         widths=0, pdf=False, energy_GeV=500., abs_cos_max=.8,
                         masses=[0.,0.,.105,.105], maximum_radiated_fraction=.04,
                         real_gluon=False)
        for folder,seed in [(self.host,11),(self.ref,12)]:
            folder.mkdir(parents=True)
            (folder/'inputs.json').write_text(json.dumps(dict(self.data,seed=seed)))
        self.host_rates('A A -> m M')
        # Scalar values chosen only to test bookkeeping. The negative rate
        # checks that a signed interference is retained through comparison.
        from math import pi, sqrt
        phase = 389379338.*.8/(16*pi*500**2)*sqrt(1-(.21/500)**2)
        table(self.ref/'rates.tsv','value_pb error_pb angles real_per_angle seed',
              [(-2*phase,phase,2,10,12)])
        table(self.ref/'integrand.csv','cosine born virtual pole soft integrated_pole remainder weight',
              [(-.5,1,-2,1,0,-1,0,-1), (.5,1,-4,1,0,-1,0,-3)])
        table(self.host/'points.tsv',
              'z born virtual pole soft integrated_pole remainder sum boson fraction real soft_limit jacobian',
              [(z,1,-2,1,0,-1,0,-1,'A',f,1,1,1) for z in (-.4,.3) for f in (.023,1e-4,1e-6)])
        self.real = [(z,'A',f,1) for z in (-.4,.3) for f in (.023,1e-4,1e-6)]
        table(self.ref/'real.tsv','z boson fraction real',self.real)

    def host_rates(self, label, rate=-50.):
        table(self.host/'rates.tsv','process host value_pb error_pb calls',
              [(label,h,rate,1,10) for h in TOOLS['HOSTS']])

    def check(self):
        return TOOLS['check'](5,'bosonpair','A A M m', self.host,self.ref,self.args)

    def test_signed_rate(self):
        out, points = self.check()
        self.assertEqual((out['status'], len(points)), ('PASS',6))
        self.assertLess(out['mg_pb'],0)

    def test_cross_platform_numeric_inputs(self):
        from math import nextafter
        x = 91.29214308315318
        for y in [nextafter(x,100),nextafter(nextafter(x,100),100)]:
            TOOLS['same_inputs']({'model':{'scale':[x]}},{'model':{'scale':[y]}})
        with self.assertRaises(ValueError):
            TOOLS['same_inputs'](x,nextafter(y,100))

    def test_quark_generations(self):
        slot = runpy.run_path(str(Path(__file__).with_name('sm-four-fermion-madloop.py')))['quark_slot']
        choices = dict(tb=['ud','cs','tb'], ut=[('u','t')], udtb=[('u','t'),('t','u')])
        ref = SimpleNamespace(SLOTS=dict(partners=['tb'],neutral=['ut'],charged=['udtb']),
                              channels=lambda name: iter(choices[name]))
        for a,b in ('ud','cs','tb'):
            self.assertEqual(slot(ref,'quarkpair',a,b),('partners','tb'))
        self.assertEqual(slot(ref,'quarkpair','u','t'),('neutral','ut'))
        self.assertEqual(slot(ref,'quarkcurrent','u','t'),('charged','udtb'))
        with self.assertRaises(ValueError):
            slot(ref,'quarkpair','t','u')
        choices['ut'].append(('u','d'))
        with self.assertRaises(ValueError):
            slot(ref,'quarkpair','u','d')

    def test_tight_cuts(self):
        angles, fractions = TOOLS['radiation_probes'](dict(self.data, abs_cos_max=.2,
                                                           maximum_radiated_fraction=1e-5))
        self.assertTrue(all(abs(z)<.2 for z in angles))
        a,b,c = fractions
        self.assertTrue(0 < c < b < a < 1.e-5)
        self.assertEqual(TOOLS['radiation_probes'](self.data), ((-.4,.3),(.023,1.e-4,1.e-6)))

    def test_high_pull(self):
        self.host_rates('A A -> m M',500.)
        self.assertEqual(self.check()[0]['status'],'REVIEW')

    def test_peak_and_duplicates(self):
        self.real[1] = (-.4,'A',1e-4,1.1)
        table(self.ref/'real.tsv','z boson fraction real',self.real)
        self.assertEqual(self.check()[0]['status'],'FAILED')
        table(self.ref/'real.tsv','z boson fraction real',self.real+[self.real[1]])
        self.assertEqual(self.check()[0]['status'],'INVALID')

    def test_cut_mismatch(self):
        (self.ref/'inputs.json').write_text(json.dumps(dict(self.data,abs_cos_max=.7)))
        self.assertEqual(self.check()[0]['status'],'INVALID')

    def test_rerun(self):
        self.host = self.root/'reports/10/5'
        self.host.mkdir(parents=True)
        self.assertEqual(TOOLS['latest'](self.root/'reports')[5],self.host)
        row = self.check()[0]
        self.assertEqual(row['status'],'MISSING')
        self.assertIn('mg_pb',row)

    def test_four_gluons_require_diagnostics(self):
        for folder in (self.host,self.ref):
            (folder/'inputs.json').write_text(json.dumps(dict(self.data,legs=['G']*4,masses=[0.]*4)))
        self.host_rates('G G -> G G')
        def check():
            return TOOLS['check'](118,'fourgluon','G G G G',self.host,self.ref,self.args)
        self.assertEqual(check()[0]['status'],'MISSING')
        phase=389379338.*.8/(32*TOOLS['pi']*500**2)
        table(self.ref/'events.csv', 'cosine max_error_over_B', [(.1,1.e-12),(.7,1.e-12)])
        table(self.ref/'rates.tsv','value_pb error_pb angles real_per_angle seed',
              [(-50.,phase,2,10,12)])
        diag=dict(real=dict(born=1.,hard=1.,unresolved=-2.-50./phase,error=0.,
                            accepted=17,draws=20,max_real_relative=3.e-12),
                  virtual=dict(mean=0.,error=1.,max_error_over_B=1.e-12))
        (self.ref/'diagnostics.json').write_text(json.dumps(diag))
        out, points = check()
        self.assertEqual((out['status'], points, out['real_checks']),('PASS', [], 17))
        diag['real']['accepted']=0
        (self.ref/'diagnostics.json').write_text(json.dumps(diag))
        self.assertEqual(check()[0]['status'],'INVALID')


if __name__ == '__main__':
    unittest.main()
