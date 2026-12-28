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
                     dict(angular_map='poles'),dict(spin_workers=4),dict(sampling='coherent-minus-loop')]:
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

    def test_parallel_survey_matches_serial_and_keeps_streams_disjoint(self):
        from threading import Barrier
        args=self.args
        outputs=[]
        def run(sub,data):
            self.assertNotEqual(bool(sub.calchep),bool(sub.madgraph))
            self.assertEqual(sub.seed,42 if sub.component==1 else 15082)
            host='n_calchep' if sub.calchep else 'MadEvent'
            self.assertEqual(sub.output.name,integrate.survey_labels(data)[sub.component-1])
            barrier.wait(timeout=5)
            value=(6 if sub.calchep else 9) / sub.component
            return [(host,(value,.25,10*sub.component),None)]
        for scheme in ('signed smooth','coherent-minus-loop'):
            data=dict(self.data,sampling=scheme)
            outputs.clear()
            for count in (1,2,4):
                with self.subTest(sampling=scheme,workers=count):
                    barrier=Barrier(count)
                    args.survey_workers=count
                    args.output=self.rows.parent/(scheme+str(count))
                    args.output.mkdir()
                    with mock.patch.object(integrate,'integrate',side_effect=run) as call:
                        rows=list(integrate.surveys(args,data))
                    self.assertEqual(call.call_count,4)
                    self.assertEqual([r[0] for r in rows],['n_calchep','MadEvent'])
                    self.assertEqual([r[1][0] for r in rows],[3.,4.5])
                    outputs.append((rows,(args.output/'components.tsv').read_bytes()))
            self.assertEqual(outputs[1:],outputs[:1]*2)

    def test_failed_parallel_component_keeps_other_completed_surveys(self):
        args=self.args
        args.survey_workers=4
        def run(sub,data):
            if sub.component==1 and sub.calchep:
                raise RuntimeError('interrupted')
            host='n_calchep' if sub.calchep else 'MadEvent'
            return [(host,(3./sub.component,.25,5),None)]
        with mock.patch.object(integrate,'integrate',side_effect=run):
            with self.assertRaisesRegex(RuntimeError,'interrupted'):
                list(integrate.surveys(args,self.data))
        args.resume_from=args.output
        (args.resume_from/'inputs.json').write_text(json.dumps(self.data))
        saved=integrate.saved_components(args,self.data)
        self.assertEqual(set(saved),{('n_calchep','negative'),('MadEvent','positive'),
                                    ('MadEvent','negative')})
        args.output=args.resume_from.parent/'retry'
        args.output.mkdir()
        with mock.patch.object(integrate,'integrate',return_value=[
                ('n_calchep',(3.,.25,5),None)]) as call, redirect_stdout(io.StringIO()):
            result=list(integrate.surveys(args,self.data,saved))
        call.assert_called_once()
        self.assertEqual(call.call_args.args[0].seed,42)
        self.assertEqual([r[1][0] for r in result],[1.5,1.5])

    def test_parallel_resume_one_host_and_reject_invalid_surveys(self):
        args=self.args
        args.survey_workers=4
        args.madgraph=None
        saved=integrate.saved_components(args,self.data)
        with mock.patch.object(integrate,'integrate') as run, redirect_stdout(io.StringIO()):
            result=list(integrate.surveys(args,self.data,saved))
        run.assert_not_called()
        self.assertEqual(result,[('n_calchep',(3.,.5,24),None)])
        for name,value in [('MadEvent',1.),('n_calchep',float('nan')),('n_calchep',-1.)]:
            with self.subTest(name=name,value=value), mock.patch.object(integrate,'integrate',
                    return_value=[(name,(value,.25,5),None)]),self.assertRaises(ValueError):
                integrate.single_survey('n_calchep',args,self.data)


class UnsignedSurveys(TestCase):
    def setUp(self):
        tmp=TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.args=Namespace(seed=42,calchep=Path('ch'),madgraph=Path('mg'),
                            survey_workers=2,output=Path(tmp.name),resume_from=None)
        self.data=dict(incoming_count=2,weight='loop squared',legs=['Z','Z','G','G'],seed=42)
        self.rows=[('n_calchep',(3.,.25,120),None),('MadEvent',(3.1,.4,212),None)]

    def test_parallel_hosts_keep_the_same_coordinates_and_report_order(self):
        from threading import Barrier, Event
        for workers in (2,4):
            self.args.survey_workers=workers
            original=vars(self.args).copy()
            both=Barrier(2)
            mad_event_done=Event()

            def run(sub,data):
                self.assertEqual((sub.seed,sub.output),(42,self.args.output))
                self.assertFalse(hasattr(sub,'component'))
                self.assertIn((sub.calchep,sub.madgraph),[(Path('ch'),None),(None,Path('mg'))])
                both.wait(timeout=5)
                if sub.madgraph:
                    yield self.rows[1]
                    mad_event_done.set()
                else:
                    self.assertTrue(mad_event_done.wait(timeout=5))
                    yield self.rows[0]

            with self.subTest(workers=workers), mock.patch.object(integrate,'integrate',side_effect=run) as call:
                self.assertEqual(list(integrate.surveys(self.args,self.data)),self.rows)
                self.assertEqual(call.call_count,2)
                self.assertEqual(vars(self.args),original)
                self.assertEqual(list(self.args.output.iterdir()),[])

    def test_only_the_requested_host_runs(self):
        for index,omit in enumerate(('madgraph','calchep')):
            args=Namespace(**vars(self.args))
            setattr(args,omit,None)
            expected=[self.rows[index]]
            with self.subTest(omit=omit), mock.patch.object(integrate,'integrate',return_value=expected) as call:
                self.assertEqual(list(integrate.surveys(args,self.data)),expected)
                call.assert_called_once()
                sub=call.call_args.args[0]
                self.assertIsNone(getattr(sub,omit))
                self.assertEqual(sub.seed,42)
                self.assertFalse(hasattr(sub,'component'))

    def test_failed_host_propagates(self):
        def run(sub,data):
            if sub.madgraph:
                raise RuntimeError('MadEvent integration failed')
            return self.rows[:1]

        with mock.patch.object(integrate,'integrate',side_effect=run):
            results=integrate.surveys(self.args,self.data)
            self.assertEqual(next(results),self.rows[0])
            with self.assertRaisesRegex(RuntimeError,'MadEvent integration failed'):
                next(results)

    def test_native_has_a_separate_worker_but_comparison_waits_for_all_three(self):
        from threading import Barrier
        ready=Barrier(3,timeout=5)
        args=self.args
        args.native_ufo=Path('ufo')
        args.survey_workers=3
        args.native_workers=2
        args.points,args.iterations=40,3
        args.precision='quadruple'
        self.data.update(status='available',widths=0,pdf=False)
        (args.output/'inputs.json').write_text(json.dumps(self.data))

        def host(sub,data):
            ready.wait()
            return [self.rows[int(bool(sub.madgraph))]]

        def native(cmd,check):
            self.assertTrue(check)
            self.assertEqual(Path(cmd[2]).name,'native_mg.py')
            self.assertEqual(json.loads(Path(cmd[3]).read_text()),self.data)
            self.assertEqual(cmd[cmd.index('--precision')+1],'quadruple')
            self.assertEqual(cmd[cmd.index('--native-workers')+1],'2')
            self.assertEqual(cmd[cmd.index('--seed')+1],'15082')
            ready.wait()
            folder=Path(cmd[cmd.index('--output')+1])
            folder.mkdir()
            (folder/'inputs.json').write_text(json.dumps(dict(self.data,seed=15082)))
            (folder/'rates.tsv').write_text(
                'process\thost\tvalue_pb\terror_pb\tcalls\nZ Z -> G G\tMG5_aMC\t3.\t.1\t180\n')
            (folder/'madloop_status.tsv').write_text(
                'madloop_calls\tstable\trescued\tstability_unknown\texceptional\n200\t190\t10\t0\t0\n')

        with mock.patch.object(integrate,'integrate',side_effect=host), \
                mock.patch.object(integrate.compare.subprocess,'run',side_effect=native) as run, \
                redirect_stdout(io.StringIO()):
            integrate.run_surveys(args,self.data,{},0.,'Z Z -> G G')
        run.assert_called_once()
        entries=(args.output/'native/comparison.tsv').read_text().splitlines()
        self.assertEqual([r.split('\t')[1] for r in entries[1:]],['n_calchep','MadEvent'])

    def test_no_comparison_after_failed_native(self):
        self.args.native_ufo=Path('ufo')
        self.args.survey_workers=3
        self.data.update(status='available',widths=0,pdf=False)
        with mock.patch.object(integrate,'surveys',return_value=self.rows), \
                mock.patch.object(integrate.compare,'native_survey',side_effect=RuntimeError('failed reference')), \
                mock.patch.object(integrate.compare,'compare') as compare,redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(RuntimeError,'failed reference'):
                integrate.run_surveys(self.args,self.data,{},0.,'Z Z -> G G')
        compare.assert_not_called()
        self.assertEqual(len((self.args.output/'rates.tsv').read_text().splitlines()),3)

    def test_native_waits_without_a_spare_worker(self):
        self.args.native_ufo=Path('ufo')
        with mock.patch.object(integrate,'surveys',return_value=self.rows), \
                mock.patch.object(integrate.compare,'run_native') as serial,redirect_stdout(io.StringIO()):
            integrate.run_surveys(self.args,self.data,{},0.,'Z Z -> G G')
        serial.assert_called_once_with(self.args,self.data,['n_calchep','MadEvent'])
