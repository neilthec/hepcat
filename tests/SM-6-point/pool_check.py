"""Run with python3 tests/SM-6-point/pool_check.py. Uses a simulated Slurm scheduler."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import campaign as c
import pool


class PoolTests(unittest.TestCase):
    def test_migration_and_rolling_claims(self):
        with TemporaryDirectory() as tmp:
            w=Path(tmp)
            submit=[]
            w.joinpath('manifest.tsv').write_text('sector\tfamily\thelicity\tlegs\n'+''.join(
                f'{s}\t{f}\tnone\th,h,h,h,h,h\n' for s,f in [
                    ('EW','sixW'),('EW','failure'),('EW','x1'),('EW','x2'),('EW','x3'),('QCD','y1'),('QCD','y2')]))
            failed=w/'sectors/EW/failure'
            failed.mkdir(parents=True)
            c.dump(failed/'summary.json',dict(errors=['physics disagreement']))
            c.dump(w/'state.json',dict(plan=1,index=0,array='10',controller='11'))
            c.dump(w/'plan-1.json',[['EW',['sixW','failure']]])
            cfg=dict(sectors=None,external=True,min_free_gb=0,python='/usr/bin/python3',cpus=2,mem='16G',
                     wall='24:00:00',account=None,partition='cluster')
            live=[['10','0','RUNNING','previous'],['11','N/A','PENDING','old-next']]
            def slurm(*args):
                if args[0]=='scontrol': return 'MaxArraySize = 3'
                if args[0]=='sbatch':
                    submit.append(args)
                    return str(1000+len(submit))
                if args[0]=='sacct': return '1003_0|TIMEOUT|0:0'
                raise AssertionError(args)
            with patch.object(c,'capture',side_effect=slurm), patch.object(pool,'live_tasks',return_value=live):
                with self.assertRaises(ValueError): pool.begin(w,cfg,2,4)
                pool.begin(w,cfg,2,2)
                self.assertEqual(c.read(w/'pool/deferred.json'),[['EW','failure']])
                self.assertEqual(c.read(w/'pool/plan.json'),[['EW','x1'],['QCD','y1'],['EW','x2'],['QCD','y2'],['EW','x3']])
                self.assertEqual(len(submit),4)
                self.assertIn('--dependency=afterany:10_0',submit[0])
                self.assertIn('--array=0-1%1',submit[0])
                self.assertFalse(any('afterany:10' in a for a in submit[2]))
                self.assertEqual(c.read(w/'state.json')['plan'],2)
                one=pool.claim(w,cfg,1,0,'1003_0')
                self.assertEqual(pool.claim(w,cfg,1,0,'1003_0'),one)
                self.assertNotEqual(pool.claim(w,cfg,1,0,'1003_1'),one)
                pool.advance(w,cfg,c.read(w/'pool/state.json'),1,0)
                self.assertEqual(c.read(w/'pool/outcomes/1003_0.json')['scheduler_state'],'TIMEOUT')
                self.assertIsNone(c.read(w/'pool/outcomes/1003_0.json')['exit'])
                self.assertEqual(c.read(w/'pool/outcomes/1003_1.json')['scheduler_state'],'UNKNOWN')
                self.assertEqual(len(submit),6)
                self.assertIsNone(pool.claim(w,cfg,1,0,'stale'))
                pool.advance(w,cfg,c.read(w/'pool/state.json'),1,0)
                self.assertEqual(len(submit),6)
                self.assertEqual(pool.claim(w,cfg,1,1,'1005_0')[2],'x2')
                self.assertEqual(c.read(w/'pool/state.json')['lanes'][0]['generation'],0)
                for family in ('a','b','c'): c.record_fault(w,2,'configuration',family)
                self.assertIsNone(pool.claim(w,cfg,1,1,'1005_1'))
                pool.advance(w,cfg,c.read(w/'pool/state.json'),1,1)
                self.assertEqual(len(submit),6)
                with self.assertRaises(ValueError): pool.begin(w,cfg,2,2,retry=True)
                live.clear()
                pool.begin(w,cfg,2,2,retry=True)
                self.assertEqual(c.read(w/'state.json')['plan'],3)
                self.assertEqual(c.read(w/'pool/deferred.json'),[])
                self.assertIn(['EW','failure'],c.read(w/'pool/plan.json'))
                self.assertTrue(any((p/'outcomes/1003_0.json').is_file() for p in (w/'pools').glob('plan-2-*')))

    def test_submission_without_a_reply_is_never_duplicated(self):
        with TemporaryDirectory() as tmp:
            w=Path(tmp)
            (w/'pool/submissions').mkdir(parents=True)
            name=pool.slurm_name(w,2,0,0,'array')
            path=w/'pool/submissions'/(name+'.json')
            c.dump(path,dict(date='2026-12-10',name=name))
            with patch.object(pool,'live_tasks',return_value=[]), patch.object(c,'capture',return_value='') as cli:
                with self.assertRaises(RuntimeError): pool.submit_once(w,{},2,0,0,'array',[])
                self.assertTrue(all(call.args[0]!='sbatch' for call in cli.call_args_list))
            with patch.object(pool,'live_tasks',return_value=[['111','0','RUNNING',name]]),patch.object(c,'capture',return_value=''):
                self.assertEqual(pool.submit_once(w,{},2,0,0,'array',[]),'111')


if __name__=='__main__':
    unittest.main()
