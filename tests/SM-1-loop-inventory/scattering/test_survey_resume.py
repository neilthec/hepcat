"""Checkpoint handling for the user-facing run_hosts.py integrator."""
from contextlib import redirect_stdout
from argparse import Namespace
import io
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest import TestCase, mock

# Several independent host projects have modules with these names.
hosts = Path(__file__).resolve().parents[3]/'csource/sm_loop_hosts'
with mock.patch.dict(sys.modules), mock.patch.object(sys, 'path', [str(hosts), *sys.path]):
    for module in hosts.glob('*.py'):
        sys.modules.pop(module.stem, None)
    import integrate


class SavedSurveys(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        path = Path(tmp.name)
        self.data = dict(incoming_count=2, sampling='signed smooth', seed=42,
                         legs=['W+','e','W+','e'], radiation_samples=32)
        self.args = Namespace(seed=42,calchep=True,madgraph=True,build_only=False,
                              output=path/'new',resume_from=path)
        self.args.output.mkdir()
        (path/'inputs.json').write_text(json.dumps(self.data))
        self.rows = path/'components.tsv'
        self.head = "host\tsquare\tseed\tpb\terror_pb\tcalls\n"
        self.prior = ("n_calchep\tpositive\t42\t5\t0.3\t11\n"
                      "MadEvent\tpositive\t42\t7\t0.3\t12\n"
                      "n_calchep\tnegative\t15082\t2\t0.4\t13\n")
        self.rows.write_text(self.head+self.prior)

    def test_resume_one_missing_piece(self):
        saved=integrate.saved_components(self.args,self.data)
        with mock.patch.object(integrate,'integrate',return_value=[
                ('MadEvent',(1.,.4,18),None)]) as call, redirect_stdout(io.StringIO()):
            results=list(integrate.surveys(self.args,self.data,saved))
        call.assert_called_once()
        sub=call.call_args.args[0]
        self.assertEqual((sub.calchep,sub.madgraph,sub.seed,sub.component),(None,True,15082,2))
        self.assertEqual(results,[('n_calchep',(3.,.5,24),None),('MadEvent',(6.,.5,30),None)])
        self.assertEqual(self.rows.read_text(),self.head+self.prior)

    def test_rejects_changes(self):
        for edit in [dict(legs=['W-','e','W-','e']),dict(seed=1),dict(radiation_samples=4),
                     dict(sampling='coherent-minus-loop')]:
            with self.subTest(edit=edit), self.assertRaises(ValueError):
                integrate.saved_components(self.args,dict(self.data,**edit))

    def test_never_treat_an_invalid_component_as_complete(self):
        for bad in ['',self.prior*2,self.prior[:-2],self.prior[:-6],self.prior.replace('0.4','nan'),
                    self.prior.replace('15082','42'),self.prior.replace('13\n','0\n'),
                    self.prior.replace('positive','virtual')]:
            self.rows.write_text(self.head+bad)
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                integrate.saved_components(self.args,self.data)

    def test_host_choice_and_second_sign_first(self):
        self.args.madgraph=None
        self.rows.write_text(self.head+self.prior.splitlines()[-1]+'\n')
        saved=integrate.saved_components(self.args,self.data)
        with mock.patch.object(integrate,'integrate',return_value=[
                ('n_calchep',(1.,.3,18),None)]) as call, redirect_stdout(io.StringIO()):
            results=list(integrate.surveys(self.args,self.data,saved))
        self.assertEqual(call.call_count,1)
        self.assertEqual(results,[('n_calchep',(-1.,.5,31),None)])
