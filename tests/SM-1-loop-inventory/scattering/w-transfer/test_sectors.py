"""Check the native photon sector bookkeeping independently of the rates."""
import json
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

from fks import Request, TASKS, denominator, emitter_groups, verify_sectors


def info(representatives, partners):
    result = [
        'DATA FKS_I_D / '+', '.join('5' for _ in representatives)+' /',
        'DATA FKS_J_D / '+', '.join(map(str,representatives))+' /',
    ]
    for i in range(1,len(representatives)+1):
        result.append(f'DATA (FKS_J_FROM_I_D({i}, 5, JPOS), JPOS = 0, {len(partners)})'
                      f' / {len(partners)}, '+', '.join(map(str,partners))+' /')
    return '\n'.join(result)


class PhotonSectors(unittest.TestCase):
    def test_public_host_options(self):
        script = Path(__file__).with_name('hosts.py')
        flags = ['--survey-workers','4','--spin-workers','4','--angular-map','poles']
        legs = list(TASKS[24])
        manifest = json.dumps(dict(legs=legs,channel=''.join(legs)))
        for extra in ([],flags):
            argv = [str(script),'24','--build','build','--spinas','spin',
                    '--madgraph','mg','--calchep','ch',*extra]
            with patch.object(sys,'argv',argv), patch.object(Path,'read_text',return_value=manifest), \
                    patch('subprocess.run',side_effect=[None,InterruptedError]) as run, \
                    self.assertRaises(InterruptedError):
                runpy.run_path(str(script),run_name='__main__')
            cmd=run.call_args.args[0]
            self.assertEqual(cmd[3].name,'run_hosts.py')
            self.assertEqual(cmd[cmd.index('--seed')+1],'23725')
            for flag in flags[::2]:
                self.assertEqual(cmd.count(flag),int(bool(extra)))
                if extra:
                    self.assertEqual(cmd[cmd.index(flag)+1],extra[extra.index(flag)+1])


    def test_identical_final_pair(self):
        for charge in ('W+','W-'):
            legs=(charge,)*4
            req=Request(TASKS.index(legs))
            groups=emitter_groups(legs,req.radiates)
            self.assertEqual(req.sectors,3)
            self.assertEqual(denominator(legs),18)
            self.assertEqual(groups,[{1},{2},{3,4}])
            for sectors in ([1,2,3],[4,2,1]):
                verify_sectors(info(sectors,[1,2,3,4]),groups)

    def test_all_reactions(self):
        for index,legs in enumerate(TASKS):
            req=Request(index)
            expected=3 if len(set(legs))==1 else 2
            self.assertEqual(req.sectors,expected)
            emitters=[i for i,p in enumerate(legs,1) if p.startswith('W')]
            verify_sectors(info(emitters[:expected],emitters),emitter_groups(legs,req.radiates))

    def test_both_beams_mandatory(self):
        for sectors in ([1,3,4],[2,3,4],[1,1,4],[1,2,3,4]):
            with self.assertRaisesRegex(ValueError,'sector'):
                verify_sectors(info(sectors,[1,2,3,4]),[{1},{2},{3,4}])

    def test_incomplete_partner_records(self):
        good=info([1,2,4],[1,2,3,4])
        for bad in (info([1,2,4],[1,2,4]),good.replace('1, 2, 3, 4','1, 2, 3, 3',1),
                    good.replace('D(2, 5','D(1, 5'),good.replace('0, 4)','0, 3)')):
            with self.assertRaisesRegex(ValueError,'partner'):
                verify_sectors(bad,[{1},{2},{3,4}])

    def test_opposite_charges_stay_distinct(self):
        groups=emitter_groups(('a','a','b','B'),lambda _: True)
        self.assertEqual(groups,[{1},{2},{3},{4}])
        with self.assertRaisesRegex(ValueError,'sector'):
            verify_sectors(info([1,2,4],[1,2,3,4]),groups)


if __name__=='__main__':
    unittest.main()
