"""Run with python3 tests/SM-6-point/revision_check.py."""
from pathlib import Path
import sys
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import campaign as c
import revision as r


class RevisionTests(unittest.TestCase):
    def test_revision_and_external_receipts_are_bound_to_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            work=Path(tmp).resolve()
            family='sample'
            sha='a'*40
            data=work/'checkout/models/amps2.mdl'
            data.parent.mkdir(parents=True)
            data.write_text('frozen lower amplitudes')
            (work/'manifest.tsv').write_text('sector\tfamily\thelicity\tlegs\nBosons\tsample\tnone\th,h,h,h,h,h\n')
            (work/'sha256.txt').write_text(r.digest(data)+'  checkout/models/amps2.mdl\n' +
                                          r.digest(work/'manifest.tsv')+'  manifest.tsv\n')
            cfg=dict(environment={},python=sys.executable,external=True,seed=123,cpus=1,min_free_gb=0)
            c.dump(work/'config.json',cfg)
            folder=work/'sectors/Bosons'/family
            folder.mkdir(parents=True)
            c.dump(folder/'summary.json',dict(errors=['old failure']))
            (work/'external').write_text('verified engine')
            version=work/'versions'/sha
            version.mkdir(parents=True)
            binary=version/'native'
            binary.write_text('revised binary')
            binary.chmod(0o700)
            c.dump(version/'source.json',dict(frozen_models=r.model_hashes(work)))
            c.dump(version/'binary.json',dict(revision=sha,sha256=r.digest(binary),model_manifest=r.digest(work/'sha256.txt')))
            driver=work/'pool/tools'
            driver.mkdir(parents=True)
            (driver/'pool.py').write_text('print("old runner")')
            (driver/'campaign.py').write_text('# old campaign')
            r.activate(work,sha,['Bosons'])
            self.assertTrue((driver/'pool.py').is_symlink())
            subprocess.run([sys.executable,str(driver/'pool.py'),'--help'],stdout=subprocess.DEVNULL,check=True)
            self.assertEqual((driver/'campaign.py').read_text(),'# old campaign')
            self.assertEqual(len(list((work/'versions/worker-scripts').glob('change-*'))),1)
            r.activate(work,sha,['Bosons'])
            self.assertEqual(len(list((work/'versions/worker-scripts').glob('change-*'))),1)
            self.assertEqual(c.read(work/'active-constructors.json'),{'Bosons':sha})

            def construct(argv, log, env):
                self.assertEqual(argv[0],binary)
                self.assertEqual(argv[1],work/'checkout')
                out=argv[2]
                out.mkdir()
                (out/'status').write_text('NATIVE_PASS')
                (out/'inputs.txt').write_text('All-incoming legs h h h h h h\nPoints 100000\nSeed 123\n')
                (out/'validation.txt').write_text('Seed 123, requested points 100000\nFeynman\tPASS\t100000\t0\t0\n')
                (out/'amplitude.expr').write_text('verified expression')
                return 0
            with patch.object(c,'run_to_log',side_effect=construct):
                self.assertEqual(c.family_worker(work,dict(cfg,external=False),'Bosons',family),0)
            self.assertEqual(c.read(folder/'native/none/constructor.json')['revision'],sha)
            self.assertEqual(len(list(folder.glob('attempt-*/previous-summary.json'))),1)
            self.assertFalse((work/'native').exists())
            data.write_text('replaced model')
            with self.assertRaisesRegex(ValueError,'models differ'):
                r.resolve(work,sha)
            data.write_text('frozen lower amplitudes')

            pilot=work/'independent'
            pilot.mkdir()
            for name in c.EXTERNAL_REPORTS:
                (pilot/name).write_text('frozen report')
            (pilot/'engine-exits.tsv').write_text('configuration\tcalchep\tmadgraph\n0\t0\t0\n')
            (pilot/'status').write_text('EXTERNAL_PASS')
            record=work/'external-input.json'
            expected=dict(family=family,seed=778,points=100000,manifest=r.digest(work/'sha256.txt'),
                          external_sha256=r.digest(work/'external'),directory=str(pilot),
                          native={'none':r.digest(folder/'native/none/amplitude.expr')})
            c.dump(record,dict(expected,native={'none':'wrong'}))
            with self.assertRaisesRegex(ValueError,'expressions differ'):
                r.adopt(work,record)
            c.dump(record,expected)
            with patch.object(c,'run_to_log',return_value=1), self.assertRaisesRegex(ValueError,'failed verification'):
                r.adopt(work,record)
            self.assertFalse((folder/'external').exists())
            with patch.object(c,'run_to_log',return_value=0) as run:
                r.adopt(work,record)
                argv=run.call_args[0][0]
                self.assertEqual(argv[-2:],[100000,778])
            self.assertTrue(c.external_pass(folder,{'none':['h']*6}))
            self.assertEqual(c.read(folder/'external/external-input.json')['native'],expected['native'])
            (folder/'native/none/amplitude.expr').write_text('modified later')
            self.assertFalse(c.external_pass(folder,{'none':['h']*6}))


if __name__=='__main__':
    unittest.main()
