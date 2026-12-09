"""Run with python3 tests/SM-6-point/campaign_check.py. No scheduler or reference engines required."""
import argparse
import hashlib
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import campaign


class CampaignTests(unittest.TestCase):
    def test_slurm_waves_signed_checkpoint_and_failed_family(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            manifest = base/'cases.tsv'
            manifest.write_text('sector\tfamily\thelicity\tlegs\n'
                                'Higgs\th6\tnone\th,h,h,h,h,h\n'
                                'Vector\tz6\tnone\tZ,Z,Z,Z,Z,Z\n')
            work = base/'results'
            attempted = []
            scheduled = []
            cfg = dict(cpus=2, mem='8G', wall='02:00:00', partition=None, account=None,
                       parallel=2, wave_size=3, sectors=None, seed=861811, min_free_gb=0,
                       external=True, environment={}, python='python3')
            work.mkdir()
            (work/'manifest.tsv').write_bytes(manifest.read_bytes())
            (work/'sectors').mkdir()
            inputs = 'Seed 861811\nPoints 100000\nAll-incoming legs '
            checks = 'Seed 861811, requested points 100000\nFeynman\tPASS\t100000\t10\t0\nFinalReduction\tPASS\t100000\t10\t0\n'
            def execute(argv, log, env):
                attempted.append(str(argv[0].name))
                log.write_text('mock job log')
                if argv[0].name=='native':
                    out = Path(argv[2]); out.mkdir()
                    (out/'inputs.txt').write_text(inputs + ' '.join(argv[6:]) + '\n')
                    (out/'validation.txt').write_text(checks)
                    (out/'amplitude.expr').write_text('mock expression')
                    (out/'status').write_text('NATIVE_PASS\n')
                    return 0
                out = Path(argv[5]); out.mkdir()
                if argv[3]=='z6': return 3
                (out/'status').write_text('EXTERNAL_PASS\n')
                for name in ('madevent-config.json','madgraph-comparison.json','madgraph-comparison.log',
                             'calchep-comparison.log','engine-exits.tsv','receipt-check.log'):
                    (out/name).write_text('mock report')
                return 0
            def scheduler(*args):
                self.assertEqual(args[0],'sbatch')
                scheduled.append(args)
                return str(len(scheduled))
            with patch.object(campaign,'capture',side_effect=scheduler), patch.object(campaign,'run_to_log',side_effect=execute):
                campaign.new_plan(work,cfg,1)
                waves=campaign.read(work/'plan-1.json')
                self.assertEqual(waves,[['Higgs',['h6']],['Vector',['z6']]])
                self.assertEqual(len(scheduled),2)
                self.assertIn('--dependency=afterany:1',scheduled[1])
                self.assertEqual(campaign.family_worker(work,cfg,'Higgs','h6'),0)
                self.assertEqual(campaign.family_worker(work,cfg,'Higgs','h6'),0)
                self.assertEqual(attempted,['native','external'])
                self.assertEqual(campaign.groups(work,cfg),[['Vector',['z6']]])
                hdir=work/'sectors/Higgs/h6'
                (hdir/'external/madgraph-comparison.json').unlink()
                self.assertEqual(campaign.groups(work,cfg),waves)
                self.assertEqual(campaign.family_worker(work,cfg,'Higgs','h6'),0)
                self.assertEqual(attempted,['native','external','external'])
                (hdir/'native/none/validation.txt').write_text(checks.replace('Feynman\tPASS','Feynman\tFAIL'))
                self.assertFalse(campaign.external_pass(hdir,{'none':['h']*6}))
                self.assertEqual(campaign.family_worker(work,cfg,'Higgs','h6'),0)
                self.assertEqual(attempted[-2:],['native','external'])
                campaign.queue(work,cfg,1,1,campaign.read(work/'state.json'))
                self.assertEqual(len(scheduled),4)
                self.assertEqual(campaign.family_worker(work,cfg,'Vector','z6'),1)
                self.assertEqual(campaign.read(work/'sectors/Vector/z6/summary.json')['status'],'EXTERNAL_INCOMPLETE')
                campaign.queue(work,cfg,1,2,campaign.read(work/'state.json'))
                self.assertTrue(campaign.read(work/'state.json')['done'])
                self.assertEqual(campaign.groups(work,dict(cfg,external=False)),[])
                self.assertEqual(campaign.groups(work,cfg),[['Vector',['z6']]])


if __name__=='__main__':
    unittest.main()
