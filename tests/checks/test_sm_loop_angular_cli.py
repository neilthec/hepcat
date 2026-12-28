"""Check the public angular option and its separation from the surveys."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


HOSTS = Path(__file__).resolve().parents[2]/'csource/sm_loop_hosts'

# Use a small analytic callback in a clean interpreter. This exercises the
# actual parser, mass ordering, integrator, reports and host selection.
LAUNCHER = """
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch
sys.path.insert(0, sys.argv.pop(1))
import integrate

def event(p):
    return 1 / (1 + p[11]**2)

def surveys(args, data, saved, shared_error, process):
    (args.output/'requested').write_text(str((bool(args.calchep), bool(args.madgraph))))

integrate.build = lambda *a: 'provider'
integrate.run_surveys = surveys
with patch('ctypes.CDLL', return_value=SimpleNamespace(hc_event=event)):
    integrate.main(Path.cwd())
"""


class AngularCLI(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.out = self.folder/'integration'
        self.data = dict(status='available', provider='gluon_lepton', incoming_count=2,
                         legs=['G','G','e','E'], masses=[0.,0.,1.,1.], model=dict(scale=1.),
                         weight='loop squared', pdf=False, widths=0, energy_GeV=10., abs_cos_max=.8)

    def launch(self, *options, status=0):
        (self.folder/'integration.json').write_text(json.dumps(self.data))
        cmd = [sys.executable, '-B', '-c', LAUNCHER, str(HOSTS),
               '--build', '.', '--models', '.', '--spinas', '.', *options]
        p = subprocess.run(cmd, cwd=self.folder, text=True, capture_output=True)
        self.assertEqual(p.returncode, status, p.stderr)
        return p

    def test_standalone_with_crossing_and_cut(self):
        self.launch('--angular','--roots','12','--cut','.5',
                    '--physical-order','e','E','G','G','--angular-rtol','1e-8')
        result = json.loads((self.out/'angular.json').read_text())
        self.assertEqual(result['legs'], ['e','E','G','G'])
        self.assertEqual(result['energy_GeV'], 12.)
        self.assertEqual(result['abs_cos_max'], .5)
        self.assertTrue(result['converged'])
        self.assertEqual(result['rtol'], 1.e-8)
        self.assertFalse((self.out/'requested').exists())
        self.assertFalse((self.out/'rates.tsv').exists())

    def test_explicit_and_default_hosts(self):
        self.launch('--angular', '--calchep', '.')
        self.assertTrue((self.out/'angular.json').is_file())
        self.assertEqual((self.out/'requested').read_text(), '(True, False)')
        self.launch('--calchep','.', '--madgraph','.', '--output','both')
        self.assertFalse((self.folder/'both/angular.json').exists())
        self.assertEqual((self.folder/'both/requested').read_text(), '(True, True)')

    def test_unresolved_grid_preserves_diagnostics(self):
        result = self.launch('--angular','--angular-order','2','--angular-max-order','4',
                             '--angular-rtol','0','--angular-atol-pb','1e-12', status=1)
        self.assertIn('did not converge',result.stderr)
        data = json.loads((self.out/'angular.json').read_text())
        self.assertFalse(data['converged'])
        self.assertEqual(data['calls'], 6)
        self.assertEqual([p['order'] for p in data['history']], [2,4])

    def test_invalid_combinations_do_not_start_a_survey(self):
        for options in (['--angular','--build-only'], ['--angular-order','4'],
                        ['--angular','--angular-max-order','4'],
                        ['--angular','--survey-workers','2']):
            self.launch(*options, status=2)
            self.assertFalse(self.out.exists())
        self.data['weight'] = 'NLO EW inclusive, no QCD'
        p = self.launch('--angular', status=2)
        self.assertIn('finite unpolarized',p.stderr)
        self.assertFalse(self.out.exists())


if __name__ == '__main__':
    unittest.main()
