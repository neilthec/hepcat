"""Check direct-family input provenance and queue behavior, without external engines."""
import importlib
from pathlib import Path
from types import SimpleNamespace
import sys
import tempfile
import unittest
from unittest.mock import patch

import campaign as c
runner = importlib.import_module('direct-external')


class DirectFamily(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name).resolve()
        self.folder = self.work/'sectors'/'probe'/'pair'
        (self.folder/'native').mkdir(parents=True)
        self.queue = runner.state_dir(self.work)
        self.members = {h:['u','U','G.'+h,'h','h','h'] for h in ('+','-')}
        self.catalog = {('probe','pair'):self.members}
        self.cfg = dict(cpus=1, seed=101, environment={})
        self.verify = {
            'verify_calchep':lambda path,count,seed:'PASS',
            'verify_madgraph':lambda path,count,seed:2}
        checker = patch.object(runner.runpy,'run_path',return_value=self.verify)
        checker.start()
        self.addCleanup(checker.stop)

    def promote(self, h, name, method='direct'):
        out = self.work/'attempts'/name
        out.mkdir(parents=True)
        (out/'status').write_text('NATIVE_PASS\n')
        (out/'inputs.txt').write_text('All-incoming legs '+' '.join(self.members[h])+
            f'\nRequested method {method}\nSeed 5\nPoints 100000\n')
        (out/'construction.txt').write_text(f'Method {method}\n')
        (out/'validation.txt').write_text('Seed 5, requested points 100000\nFeynman\tPASS\t100000\t100000\t0\n')
        (out/'amplitude.expr').write_bytes(b'HEPCAT-EXPRESSION-GRAPH 1\n'+name.encode())
        dest = self.folder/'native'/h
        if dest.is_symlink():
            dest.unlink()
        dest.symlink_to(out)
        return out

    def refresh(self):
        runner.refresh(self.work,self.queue,self.catalog,0)

    def finish(self):
        return runner.run_family(self.work,self.queue,self.folder,self.members,self.cfg,self.work)

    def good_engine(self, work,cfg,plan,family,attempt,native,scratch,env):
        for h in self.members:
            self.assertTrue((native/h).is_symlink())
            self.assertTrue((native/h/'amplitude.expr').read_bytes().startswith(b'HEPCAT-EXPRESSION-GRAPH 1\n'))
        out = attempt/'external'
        out.mkdir()
        for report in c.EXTERNAL_REPORTS:
            (out/report).write_text('test report')
        (out/'engine-exits.tsv').write_text('configuration\tcalchep\tmadgraph\n0\t0\t0\n')
        (out/'status').write_text('EXTERNAL_PASS\n')
        return 0

    def test_only_explicit_skips_are_accepted_and_madgraph_cannot_be_partial(self):
        for label in self.members:
            self.promote(label,label)
        self.refresh()
        (self.work/'sha256.txt').write_text('original manifest')
        (self.work/'external').write_text('dummy binary')
        def mg_only(argv, log, env):
            self.assertNotIn('--with-calchep',argv)
            self.good_engine(self.work,self.cfg,'direct','pair',log.parent,argv[4],self.work,env)
            out = log.parent/'external'
            (out/'calchep-comparison.log').unlink()
            (out/'engine-exits.tsv').write_text('configuration\tcalchep\tmadgraph\n0\tSKIPPED\t0\n')
            return 0
        with patch.object(c,'run_to_log',side_effect=mg_only):
            self.verify['verify_madgraph'] = lambda *args:1
            self.assertTrue(self.finish())
            self.assertFalse(c.external_pass(self.folder,self.members))
            self.assertEqual(c.read(self.queue/'outcomes/pair')['status'],'EXTERNAL_ERROR')
            self.verify['verify_madgraph'] = lambda *args:2
            self.promote('+','replacement')
            self.refresh()
            self.assertTrue(self.finish())
        saved = c.read(self.queue/'outcomes/pair')
        self.assertEqual(saved['engines']['calchep'],{'status':'SKIPPED'})
        self.assertEqual(saved['engines']['madgraph']['helicities'],2)
        self.assertTrue(c.external_pass(self.folder,self.members))
        self.assertFalse(c.external_pass(self.folder,self.members,with_calchep=True))
        (self.folder/'external/madgraph-comparison.log').unlink()
        self.assertFalse(c.external_pass(self.folder,self.members))

    def test_with_calchep_is_passed_to_the_validator(self):
        for label in self.members:
            self.promote(label,label)
        self.refresh()
        (self.work/'sha256.txt').write_text('original manifest')
        (self.work/'external').write_text('dummy binary')
        c.dump(self.work/'config.json',dict(self.cfg,min_free_gb=0))
        def both(argv, log, env):
            self.assertEqual(argv[-1],'--with-calchep')
            return self.good_engine(self.work,self.cfg,'direct','pair',log.parent,argv[4],self.work,env)
        args = SimpleNamespace(action='run',workers=1,poll_seconds=1,once=True,
                               family='pair',validator=None,with_calchep=True)
        with patch.object(c,'run_to_log',side_effect=both):
            runner.run(args,self.work,self.catalog,self.queue)
        self.assertTrue(c.external_pass(self.folder,self.members,with_calchep=True))
        (self.folder/'external/calchep-comparison.log').unlink()
        self.assertFalse(c.external_pass(self.folder,self.members))

    def test_signed_family_and_replacement(self):
        self.promote('+','first-plus')
        self.refresh()
        self.assertFalse((self.queue/'ready/pair').exists())
        self.promote('-','first-minus')
        self.refresh()
        with patch.object(c,'external_attempt',side_effect=self.good_engine) as engine:
            self.assertTrue(self.finish())
            self.assertTrue(c.external_pass(self.folder,self.members))
            self.refresh()
            self.assertFalse(self.finish())
            self.assertEqual(engine.call_count,1)
            self.promote('+','second-plus')
            self.refresh()
            self.assertTrue(self.finish())
            self.assertEqual(engine.call_count,2)
            self.assertEqual(c.read(self.queue/'outcomes/pair')['sources']['+'],'attempts/second-plus')

    def test_reject_other_constructor_and_preserve_attempt(self):
        self.promote('+','plus',method='ordinary')
        self.promote('-','minus')
        self.refresh()
        with patch.object(c,'external_attempt') as engine:
            self.assertTrue(self.finish())
            engine.assert_not_called()
        outcome = c.read(self.queue/'outcomes/pair')
        self.assertEqual(outcome['status'],'EXTERNAL_ERROR')
        self.assertTrue((self.work/outcome['attempt']/'direct-external.json').is_file())
        self.assertFalse((self.folder/'external').exists())

    def test_superseded_inputs_keep_old_receipt_private(self):
        for label in self.members:
            self.promote(label,label)
        self.refresh()
        def replacement(*args):
            self.good_engine(*args)
            self.promote('+','revision')
            return 0
        with patch.object(c,'external_attempt',side_effect=replacement):
            self.assertTrue(self.finish())
        self.assertFalse((self.folder/'external').exists())
        self.assertEqual(c.read(self.queue/'outcomes/pair')['status'],'SUPERSEDED_INPUT')
        self.refresh()
        self.assertTrue((self.queue/'ready/pair').is_file())

    def test_nonblocking_lock_claim(self):
        for label in self.members:
            self.promote(label,label)
        self.refresh()
        with runner.try_lock(self.queue/'locks/pair') as acquired:
            self.assertTrue(acquired)
            self.assertFalse(self.finish())
        self.assertTrue((self.queue/'ready/pair').exists())

    def test_new_build_claims_a_queued_family_once(self):
        for label in self.members:
            self.promote(label,label)
        self.refresh()
        validator = Path(sys.executable).resolve()
        args = SimpleNamespace(action='run',workers=1,poll_seconds=1,once=True,
                               family='pair',validator=validator)
        c.dump(self.work/'config.json',dict(self.cfg,min_free_gb=0))
        (self.work/'sha256.txt').write_text('original manifest')

        def invoke(argv, log, env):
            self.assertEqual(argv[0],validator)
            self.assertEqual(env['nParProc'], '0')
            self.assertFalse(self.finish())  # Competing worker on the original build.
            rc = self.good_engine(self.work,self.cfg,'direct','pair',log.parent,argv[4],self.work,env)
            for name in ('calchep-chart.csv', 'calchep-replay.json'):
                (log.parent/'external'/name).write_text('original')
            return rc

        with patch.object(c,'run_to_log',side_effect=invoke) as engine:
            runner.run(args,self.work,self.catalog,self.queue)
            passed = c.read(self.queue/'outcomes/pair')
            self.assertNotIn('retry_of',passed)
            self.assertTrue(c.external_pass(self.folder,self.members))
            self.assertEqual(passed['validator_sha256'],c.file_digest(validator))
            with self.assertRaisesRegex(SystemExit,'not queued'):
                runner.run(args,self.work,self.catalog,self.queue)
            engine.assert_called_once()
            for name in ('calchep-chart.csv', 'calchep-replay.json'):
                report = self.folder/'external'/name
                report.write_text('changed')
                self.assertFalse(c.external_pass(self.folder,self.members))
                report.write_text('original')

    def test_new_worker_records_a_first_failure_without_retrying(self):
        for label in self.members:
            self.promote(label,label)
        self.refresh()
        args = SimpleNamespace(action='run',workers=1,poll_seconds=1,once=True,
                               family=None,validator=Path(sys.executable))
        c.dump(self.work/'config.json',dict(self.cfg,min_free_gb=0))
        (self.work/'sha256.txt').write_text('original manifest')
        with patch.object(c,'run_to_log',return_value=1) as engine:
            runner.run(args,self.work,self.catalog,self.queue)
            failed = c.read(self.queue/'outcomes/pair')
            self.assertEqual(failed['status'],'EXTERNAL_INCOMPLETE')
            self.assertNotIn('retry_of',failed)
            self.assertEqual(failed['validator_sha256'],c.file_digest(args.validator))
            self.refresh()
            self.assertFalse(self.finish())
            engine.assert_called_once()

    def test_validator_retry_keeps_hold_until_verified(self):
        for label in self.members:
            self.promote(label,label)
        self.refresh()
        path = self.queue/'outcomes/pair'
        with patch.object(c,'external_attempt',return_value=1):
            self.assertTrue(self.finish())
        failed = c.read(path)
        attempt = self.work/failed['attempt']
        validator = self.work/'new-validate'
        validator.write_text('rebuilt validator')
        validator.chmod(0o755)
        (self.work/'sha256.txt').write_text('original manifest')

        def retry():
            return runner.run_family(self.work,self.queue,self.folder,self.members,
                                     self.cfg,self.work,validator=validator,retry=True)

        def verify_command(argv, log, env):
            self.assertEqual(argv[0],validator)
            self.assertEqual(argv[-3:],[100000,101,1])
            self.assertEqual(c.read(path),failed)
            self.assertFalse((self.queue/'ready/pair').exists())
            return self.good_engine(self.work,self.cfg,'direct','pair',log.parent,argv[4],self.work,env)

        with patch.object(c,'run_to_log',return_value=1):
            self.assertFalse(retry())
        self.assertEqual(c.read(path),failed)
        with patch.object(c,'run_to_log',side_effect=verify_command):
            self.assertTrue(retry())
        passed = c.read(path)
        self.assertTrue(c.external_pass(self.folder,self.members))
        self.assertEqual(passed['retry_of'],failed['attempt'])
        self.assertEqual(passed['validator_sha256'],c.file_digest(validator))
        self.assertEqual(c.read(attempt/'direct-external.json'),failed)
        self.assertEqual(passed['expression_sha256'],failed['expression_sha256'])
        with self.assertRaises(ValueError):
            retry()
        self.assertEqual(c.read(path),passed)

    def test_retry_refuses_changed_graph(self):
        for label in self.members:
            self.promote(label,label)
        self.refresh()
        with patch.object(c,'external_attempt',return_value=1):
            self.finish()
        path = self.queue/'outcomes/pair'
        failed = c.read(path)
        with (self.folder/'native/+/amplitude.expr').open('ab') as graph:
            graph.write(b'changed')
        with patch.object(c,'external_attempt') as engine:
            self.assertFalse(runner.run_family(self.work,self.queue,self.folder,self.members,
                                               self.cfg,self.work,validator=Path(sys.executable),retry=True))
            engine.assert_not_called()
        self.assertEqual(c.read(path),failed)

    def test_missing_engine_keeps_other_engine_receipt(self):
        def absent(*args):
            raise FileNotFoundError('MadGraph report missing')
        self.verify['verify_madgraph'] = absent
        outcomes = runner.engine_outcomes(self.work,self.folder,101)
        self.assertEqual(outcomes['calchep'],dict(status='PASS',points=100000))
        self.assertEqual(outcomes['madgraph']['status'],'INCOMPLETE')

    def test_status_counts_independent_engines_before_both_pass(self):
        partial = dict(status='EXTERNAL_INCOMPLETE', engines={
            'calchep':{'status':'PRECISION_REPLAY_PASS'}, 'madgraph':{'status':'INCOMPLETE'}})
        c.dump(self.queue/'outcomes/pair',partial)
        (self.queue/'outcomes/tmp-pending').write_text('{')
        report = runner.status(self.work,self.catalog,self.queue)
        self.assertEqual(report['families_by_status'],{'EXTERNAL_INCOMPLETE':1})
        self.assertEqual(report['engines'],{'calchep':{'PRECISION_REPLAY_PASS':1},
                                         'madgraph':{'INCOMPLETE':1}})


if __name__ == '__main__':
    unittest.main()
