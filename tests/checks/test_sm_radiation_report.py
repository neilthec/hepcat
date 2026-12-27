"""Check the published benchmark and exercise rejection paths with artificial data."""
import csv
import json
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

TOOLS = runpy.run_path(str(Path(__file__).resolve().parents[1]/
                           'SM-1-loop-inventory/radiation-report.py'))


SURVEY = runpy.run_path(str(Path(__file__).resolve().parents[1]/
                            'SM-1-loop-inventory/radiation-survey.py'))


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
                         real_gluon=False, sampling='signed smooth')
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
        self.virtual = [[term,z,'',value,value,0.] for z,v in [(-.5,-2.),(.5,-4.)] for term,value in
                        zip(('born','virtual','pole','soft','integrated_pole'),(1.,v,1.,0.,-1.))]
        self.write_virtual(self.virtual)
        self.real = [(z,'A',f,1) for z in (-.4,.3) for f in (.023,1e-4,1e-6)]
        table(self.ref/'real.tsv','z boson fraction real',self.real)

    def test_failed_export_supersedes_old_results(self):
        from unittest.mock import patch
        from subprocess import CalledProcessError
        args = ['radiation-survey.py','--index','5','--records',str(self.root),
                '--run-id','21','--native-ufo','ufo','--build','build','--output','out']
        with patch('sys.argv',args), patch('builtins.print'), patch(
                'subprocess.run',side_effect=CalledProcessError(1,'export')):
            with self.assertRaises(CalledProcessError):
                SURVEY['main']()
        self.assertEqual(len(TOOLS['inventory'](self.root)),197)
        host,ref = (TOOLS['latest'](self.root/key)[5] for key in ('reports','references'))
        row,_ = TOOLS['check'](5,'bosonpair','A A M m',host,ref,self.args)
        self.assertEqual((row['host_job'],row['reference_job'],row['status']),('21','21','MISSING'))
        for run in (20,21):
            with self.assertRaisesRegex(ValueError,'larger --run-id'):
                SURVEY['reserve'](self.root,5,run)
        SURVEY['reserve'](self.root,6,21)

    def host_rates(self, label, rate=-50., shared=0.):
        from math import hypot
        table(self.host/'rates.tsv','process host value_pb error_pb calls',
              [(label,h,rate,hypot(1.,shared),10) for h in TOOLS['HOSTS']])
        self.parts = [[h,sign,seed,value,error,calls] for h in TOOLS['HOSTS']
                      for sign,seed,value,error,calls in [
                          ('positive',11,max(rate,0.)+1.,.6,4),
                          ('negative',15051,max(-rate,0.)+1.,.8,6)]]
        self.write_parts(self.parts)

    def write_parts(self, parts):
        table(self.host/'components.tsv','host square seed pb error_pb calls',parts)

    def check(self):
        return TOOLS['check'](5,'bosonpair','A A M m', self.host,self.ref,self.args)

    def write_virtual(self, rows):
        table(self.ref/'points.tsv','term cosine fraction spinas reference normalized_error',rows)

    def test_virtual_grid(self):
        self.assertEqual(self.check()[0]['virtual_checks'],2)
        for rows in [self.virtual[:-1],self.virtual+[self.virtual[0]]]:
            self.write_virtual(rows)
            self.assertEqual(self.check()[0]['status'],'INVALID')
        self.virtual[1][3:] = [2.,-2.,4.]
        self.write_virtual(self.virtual)
        self.assertEqual(self.check()[0]['status'],'FAILED')
        self.virtual[1][3:] = [2.,2.,0.]
        self.write_virtual(self.virtual)
        self.assertEqual(self.check()[0]['status'],'INVALID')
        (self.ref/'points.tsv').unlink()
        self.assertEqual(self.check()[0]['status'],'MISSING')

    def test_benchmark_settings(self):
        from collections import Counter
        survey = SURVEY
        rows = [survey['benchmark_settings'](i,*row)
                for i,row in enumerate(survey['families']())]
        self.assertEqual(Counter(r['points'] for r in rows), {12:25,24:122,64:23,160:27})
        self.assertEqual(Counter(r['reference_points'] for r in rows), {16:150,64:35,128:12})
        self.assertEqual(sum('jet_draws' in r for r in rows), 1)
        self.assertEqual(sum(bool(r.get('map_cut')) for r in rows), 36)
        for r in rows:
            self.assertNotEqual(r['reference_seed'],r['seed'])
            self.assertTrue(1 <= r['seed'] <= 30080)
            self.assertTrue(r['reference_points']%2==0)

    def test_benchmark_flags_changed_seed_or_grid(self):
        import random
        profile = SURVEY['benchmark_settings'](5,'bosonpair','A A M m')
        row, _ = self.check()
        self.assertEqual(row['status'],'PASS')
        from math import pi
        m = dict(mz=91.29214308315318,mw=80.385,mh=125.,scale=91.29214308315318,
                 alpha=.31333**2/(4*pi),alpha_s=1.117**2/(4*pi),
                 fermions=[172.5,4.2,1.3,.095,.00216,.00470,.0005,.105,1.777])
        good = dict(self.data,model=m,**profile)
        with self.assertRaisesRegex(ValueError,'model parameters'):
            TOOLS['benchmark_inputs'](dict(good,model=dict(m,scale=500.)))
        with self.assertRaisesRegex(ValueError,'external masses'):
            TOOLS['benchmark_inputs'](dict(good,masses=[0.,0.,0.,0.]))
        (self.host/'inputs.json').write_text(json.dumps(good))
        row['virtual_checks']=n=profile['reference_points']
        rng=random.Random(profile['reference_seed'])
        angles=[(.8*((i//2+rng.random())*4/n-1),) for i in range(n)]
        table(self.ref/'rates.tsv','seed real_per_angle',
              [(profile['reference_real_seed'],profile['reference_samples'])])
        def audit():
            table(self.ref/'integrand.csv','cosine',angles)
            return TOOLS['benchmark_row'](row,self.host,self.ref,profile)
        self.assertEqual(audit()['reference_real_seed'],profile['reference_real_seed'])
        angles[1]=(angles[1][0]+.001,)
        with self.assertRaisesRegex(ValueError,'angular seed'):
            audit()
        (self.host/'inputs.json').write_text(json.dumps(dict(good,seed=0)))
        with self.assertRaisesRegex(ValueError,'benchmark seed'):
            audit()

    def test_published_radiation_grid(self):
        # This is the small, versioned regression fixture. Independent runs
        # never read it. Validate the association of process and settings.
        import math
        inventory = SURVEY['families']()
        path = Path(__file__).resolve().parents[1]/'SM-1-loop-inventory/radiation-rates.tsv'
        rows = TOOLS['read_table'](path)
        self.assertEqual(len(rows), len(inventory))
        for i, ((kind,legs), row) in enumerate(zip(inventory,rows)):
            with self.subTest(index=i):
                self.assertEqual((int(row['index']), row['group'], row['incoming_family']),
                                 (i,kind,legs))
                process = dict(self.data,legs=row['process'].replace(' -> ',' ').split())
                self.assertEqual(TOOLS['process'](process,legs),row['process'])
                settings = SURVEY['benchmark_settings'](i,kind,legs)
                for key,value in settings.items():
                    self.assertEqual(row[key], str(value))
                self.assertEqual(row['map_cut'],str(settings.get('map_cut',False)))
                self.assertEqual(int(row['virtual_checks']), settings['reference_points'])
                if kind=='fourgluon':
                    self.assertEqual(int(row['reference_real_seed']),settings['reference_seed'] ^ 0x629ad73b)
                    self.assertTrue(0 < int(row['real_checks']) <= settings['jet_draws'])
                else:
                    self.assertIn(int(row['real_checks']), (6,12))
                for x in ('max_virtual_over_born','max_real_relative','max_pole_over_born'):
                    self.assertTrue(0 <= float(row[x]) < 1.e-7)
                self.assertGreater(float(row['mg_error_pb']),0)
                for host in TOOLS['HOSTS']:
                    self.assertGreater(int(row[host+'_calls']),0)
                    self.assertGreater(float(row[host+'_error_pb']),0)
                    pull = ((float(row[host+'_pb'])-float(row['mg_pb']))/
                            math.hypot(float(row[host+'_error_pb']),float(row['mg_error_pb'])))
                    self.assertAlmostEqual(pull,float(row[host+'_pull']),places=12)
                    self.assertLessEqual(abs(pull),4.)


    def test_host_angular_default(self):
        # Use the same entry point as run_hosts.py. Only the numerical
        # build is replaced, so the real parser and C++ flags are checked.
        source = Path(__file__).resolve().parents[2]/'csource/sm_loop_hosts'
        launcher = """from pathlib import Path
import sys
sys.path.insert(0,sys.argv.pop(1))
import integrate
def headers(args,project,data):
    args.component=1
    integrate.configure(args,args.output)
integrate.build=headers
integrate.main(Path.cwd())
"""
        info = dict(self.data,legs=['W-','A','Ne','e'],masses=[80.385,0.,0.,.0005],
                    model=dict(mz=91.292,mw=80.385,mh=125.,scale=91.292),
                    weight='NLO EW with radiation veto',radiation='massive subtraction',
                    provider='boson_pair',channel='W-A')
        jets = dict(info,legs=['G']*4,masses=[0.]*4,radiation='gluon jets',
                    provider='four_gluon',jet_radius=.4,soft_slicing=.001,collinear_slicing=1.e-6)
        for sample in (info,jets):
            (self.root/'integration.json').write_text(json.dumps(sample))
            for key,flags,enabled in [('default',[],True),('map',['--map-cut'],True),
                                      ('poles',['--angular-map','poles'],True),
                                      ('direct',['--no-map-cut'],False)]:
                dest = self.root/(sample['provider']+'-'+key)
                command = [sys.executable,'-B','-c',launcher,str(source),'--build','.',
                           '--spinas','.','--models','.','--build-only','--output',str(dest),*flags]
                result = subprocess.run(command,cwd=self.root,text=True,capture_output=True)
                self.assertEqual(result.returncode,0,result.stderr)
                data = json.loads((dest/'inputs.json').read_text())
                self.assertEqual(bool(data.get('map_cut')),enabled)
                self.assertEqual('#define HC_MAP_CUT' in (dest/'inputs.h').read_text(),enabled)
                self.assertEqual(data['abs_cos_max'],sample['abs_cos_max'])
                self.assertEqual(data.get('angular_map','linear'),'poles' if key=='poles' else 'linear')
            invalid = subprocess.run(command+['--angular-map','poles'], cwd=self.root,
                                     text=True,capture_output=True)
            self.assertNotEqual(invalid.returncode,0)
            self.assertIn('--angular-map poles requires --map-cut',invalid.stderr)

    def test_survey_angular_options(self):
        benchmark = ['--benchmark','--calchep','ch','--madgraph','mg','--native-ufo','ufo']
        mapped = next(i for i,f in enumerate(SURVEY['families']())
                      if SURVEY['benchmark_settings'](i,*f).get('map_cut'))
        for index,options,expected in [(22,[],'--map-cut'),(36,['--no-map-cut'],'--no-map-cut'),
                                       (22,benchmark,'--no-map-cut'),(mapped,benchmark,'--map-cut')]:
            argv=['survey','--index',str(index),'--build','b','--output','out',*options]
            with patch.object(sys,'argv',argv), patch('subprocess.run') as run, \
                    patch.dict(SURVEY['main'].__globals__,probe=lambda path:None), patch('builtins.print'):
                SURVEY['main']()
            flags=run.call_args.args[0]
            self.assertEqual([x for x in flags if x in ('--map-cut','--no-map-cut')],[expected])

    def test_cut_mapping(self):
        tool = SURVEY
        data = dict(self.data, map_cut=True)
        def direct(p,part):
            z=p[11]/(p[8]**2-.105**2)**.5
            return 1.+part if abs(z)<.8 else 0.
        def mapped(p,part):
            return .8*(1.+part)
        lib=SimpleNamespace(hc_event_part=direct,hc_mapped_part=mapped)
        tool['check_angular_map'](lib,data)
        TOOLS['same_inputs'](TOOLS['physical'](data),self.data)
        lib.hc_mapped_part=direct
        with self.assertRaises(ValueError):
            tool['check_angular_map'](lib,data)

    def test_signed_rate(self):
        out, points = self.check()
        self.assertEqual((out['status'], len(points)), ('PASS',6))
        self.assertLess(out['mg_pb'],0)

    def test_signed_components(self):
        for col,value in enumerate(['MadEvent','negative',15051,2.,.7,5]):
            with self.subTest(column=col):
                rows = [r.copy() for r in self.parts]
                rows[0][col] = value
                self.write_parts(rows)
                self.assertEqual(self.check()[0]['status'],'INVALID')
        self.write_parts(self.parts[:-1])
        self.assertEqual(self.check()[0]['status'],'INVALID')
        (self.host/'components.tsv').unlink()
        self.assertEqual(self.check()[0]['status'],'MISSING')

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

    def test_transfer_poles(self):
        # The bottom shell lies at z=0.34428 at 250 GeV. At 300 GeV the
        # Born pole moves to 0.80987 but recoil can move it below 0.8.
        wh = [80.385,125.,172.5,4.2]
        check = TOOLS['check_transfers']
        for energy,masses in [(250.,wh), (300.,wh), (94.,[0.,91.29214308315318,1.3,1.3])]:
            for legs in (masses, masses[1::-1]+masses[2:], masses[:2]+masses[:1:-1]):
                with self.subTest(energy=energy,legs=legs):
                    with self.assertRaisesRegex(ValueError,'zero-width exchange'):
                        check(energy,.8,.04,legs)
        check(300.,.5,.04,wh)
        check(300.,.8,.0001,wh)

    def test_default_transfers(self):
        masses = {'A':0.,'G':0.,'W+':80.385,'W-':80.385,'Z':91.29214308315318,
                  'h':125.,'t':172.5,'b':4.2,'u':.00216,'d':.00470,'s':.095,
                  'c':1.3,'e':.0005,'m':.105,'l':1.777,'ne':0.,'nm':0.,'nl':0.}
        path = Path(__file__).resolve().parents[1]/'SM-1-loop-inventory/radiation-rates.tsv'
        with path.open() as stream:
            rows = [r for r in csv.DictReader(stream,delimiter='\t') if r['group']!='fourgluon']
        self.assertEqual(len(rows),196)
        for row in rows:
            legs = row['process'].replace(' -> ',' ').split()
            with self.subTest(process=row['process']):
                TOOLS['check_transfers'](500.,.8,.04,
                    [masses[p if p in masses else p.lower()] for p in legs])

    def test_jet_slicing_hierarchy(self):
        check = TOOLS['check_jet_resolution']
        for soft,collinear in [(.001,1.e-6),(.002,1.e-6),(.0005,1.e-6),
                               (.001,2.e-6),(.001,5.e-7),(.0005,2.5e-7)]:
            check(.8,soft,collinear,.4)
        with self.assertRaisesRegex(ValueError,'jet radius'):
            check(.8,.001,1.e-6,.001)

    def test_tight_cuts(self):
        angles, fractions = TOOLS['radiation_probes'](dict(self.data, abs_cos_max=.2,
                                                           maximum_radiated_fraction=1e-5))
        self.assertTrue(all(abs(z)<.2 for z in angles))
        a,b,c = fractions
        self.assertTrue(0 < c < b < a < 1.e-5)
        self.assertEqual(TOOLS['radiation_probes'](self.data), ((-.4,.3),(.023,1.e-4,1.e-6)))

    def test_invalid_reference_sampling(self):
        for error,n in [(0., 4), (1., 3)]:
            table(self.ref/'rates.tsv','value_pb error_pb angles real_per_angle seed',
                  [(-2.,error,n,10,12)])
            with self.assertRaisesRegex(ValueError,'invalid reference sampling'):
                TOOLS['reference_rate'](self.ref,{})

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
            (folder/'inputs.json').write_text(json.dumps(dict(self.data,legs=['G']*4,masses=[0.]*4,seed=11,
                                                soft_slicing=.001,collinear_slicing=1.e-6,jet_radius=.4,
                                                model=dict(scale=500,alpha_s=.1))))
        self.host_rates('G G -> G G',shared=2.)
        def check():
            return TOOLS['check'](118,'fourgluon','G G G G',self.host,self.ref,self.args)
        self.assertEqual(check()[0]['status'],'MISSING')
        phase=389379338.*.8/(32*TOOLS['pi']*500**2)
        from math import log, pi
        events,control = [],[]
        for z,weight in [(.1,-1),(.7,1)]:
            t,u = (1-z)/2,(1+z)/2
            p1 = .1/(2*pi)*(6*((1+u*u)*log(t)+(1+t*t)*log(u))/(1+t*t+u*u)-22)
            p2 = -.6/pi
            row = [500.,z,1.,weight*.2/(1-z)**2,p1,p2]
            events.append(row+[0.])
            control.append(row+[500.])
        fields = 'energy cosine born virt pole double max_error_over_B'
        table(self.ref/'events.csv',fields,events)
        table(self.ref/'averaged.csv','energy cosine born re ir_re ir2_re mu',control)
        table(self.ref/'rates.tsv','value_pb error_pb angles real_per_angle seed',
              [(-50.,phase,2,10,12)])
        diag=dict(real=dict(born=1.,hard=1.,unresolved=-2.-50./phase,error=0.,
                            accepted=17,draws=20,max_real_relative=3.e-12),
                  virtual=dict(mean=0.,error=1.,max_error_over_B=0.))
        (self.ref/'diagnostics.json').write_text(json.dumps(diag))
        self.assertEqual(check()[0]['status'],'MISSING')
        for error in (0.,-2.,2.):
            (self.host/'radiation.json').write_text(json.dumps(dict(shared_sampling_error_pb=error)))
            if error != 2.:
                self.assertEqual(check()[0]['status'],'INVALID')
        out, points = check()
        self.assertEqual((out['status'], points, out['real_checks']),('PASS', [], 17))
        self.assertLess(out['max_pole_over_born'],1.e-14)
        for field,bad in [('accepted',16.5),('draws',20.),('error',-1.),('max_real_relative',-1.)]:
            with self.subTest(field=field):
                broken = dict(diag, real={**diag['real'],field:bad})
                (self.ref/'diagnostics.json').write_text(json.dumps(broken))
                self.assertEqual(check()[0]['status'],'INVALID')
        (self.ref/'diagnostics.json').write_text(json.dumps(diag))
        events[0][5] = control[0][5] = p2+0.01
        table(self.ref/'events.csv',fields,events)
        table(self.ref/'averaged.csv','energy cosine born re ir_re ir2_re mu',control)
        self.assertEqual(check()[0]['status'],'FAILED')
        diag['real']['accepted']=0
        (self.ref/'diagnostics.json').write_text(json.dumps(diag))
        self.assertEqual(check()[0]['status'],'INVALID')


if __name__ == '__main__':
    unittest.main()
