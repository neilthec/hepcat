"""Structural checks. These never certify a numerical integration."""
import csv
import json
import runpy
import tempfile
from pathlib import Path
import unittest

import report
import quark_r2

HERE = Path(__file__).resolve().parent


class NativeTests(unittest.TestCase):
    def test_reactions(self):
        requests = [report.Request(mode,i) for mode,n in [('neutral',90),('massive',160)]
                    for i in range(n)]
        keys = [(r.name,r.order) for r in requests]
        self.assertEqual(len(set(keys)),250)
        self.assertEqual(len({r.name for r in requests}),154)
        with (HERE.parent/'radiation-rates.tsv').open() as f:
            expected = {r['process'] for r in csv.DictReader(f, delimiter='\t')
                        if r['group'] in ('bosonpair','chargedboson')}
        self.assertEqual({r.name for r in requests if r.cut == 'veto'}, expected)
        self.assertEqual(sum(r.keep_born for r in requests),154)
        self.assertEqual(sum(r.factor == 4 for r in requests),42)
        self.assertTrue(all(r.sectors>=2 for r in requests))

    def test_finished_native_parameter_precision(self):
        with tempfile.TemporaryDirectory() as td:
            work=Path(td)
            project=work/'ref10'
            card=project/'bin/internal/check_param_card.py'
            card.parent.mkdir(parents=True)
            (project/'SubProcesses/P0_dummy').mkdir(parents=True)
            log=project.with_suffix('.xsect.log')
            low="('%e'%float(value))\\n"
            full="('%.16e'%float(value))\\n"
            card.write_text(low*2)
            for text in (None, 'Generating'):
                if text:
                    log.write_text(text)
                with self.assertRaisesRegex(ValueError,'Incomplete native integration'):
                    report.audit.audit(work,object())
            log.write_text('Run complete')
            for text in (low*2,full+low,full,full*2+low):
                card.write_text(text)
                with self.assertRaisesRegex(ValueError,'Parameter precision'):
                    report.audit.audit(work,object())

    def test_signed_quark_rate(self):
        data=dict(inclusive_qcd=True,sampling="signed smooth",seed=41)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)
            rates=[]
            with (path/"components.tsv").open("w") as f:
                f.write("host\tsquare\tseed\tpb\terror_pb\tcalls\n")
                for host in ("n_calchep","MadEvent"):
                    f.write(f"{host}\tpositive\t41\t0.1\t0.03\t60\n")
                    f.write(f"{host}\tnegative\t15081\t0.2\t0.04\t80\n")
                    rates.append(dict(host=host,value_pb=-.1,error_pb=.05,calls=140))
            check=report.massive.inclusive.check_components
            check(path,data,rates)
            for field,x in [('calls',60),('error_pb',.07),('value_pb',.1)]:
                with self.assertRaises(ValueError):
                    check(path,data,[rates[0],dict(rates[1],**{field:x})])

    def test_inclusive_qcd(self):
        qcd = [report.Request("massive",i) for i in range(124,160)]
        self.assertEqual(len({r.name for r in qcd}), 36)
        for r in qcd:
            self.assertEqual((r.cut,r.order,r.sectors,r.keep_born),("inclusive","QCD",2,False))
            self.assertFalse(r.beam_map)
            self.assertFalse(quark_r2.required(r.legs, r.order))
            cut=report.massive.measurement(r.legs, r.cut, r.order)
            self.assertIn('ipdg(i).eq.21',cut)
            self.assertEqual('400D0' in cut, r.factor==1)

    def test_gluon_pairs(self):
        requests = [report.Request('gluon', i) for i in range(60)]
        with (HERE.parent/'radiation-rates.tsv').open() as f:
            expected = {r['process'] for r in csv.DictReader(f, delimiter='\t')
                        if r['group']=='gluonquark'}
        self.assertEqual({(r.name,r.order) for r in requests},
                         {(p,o) for p in expected for o in ('QED','QCD')})
        self.assertEqual(sum(r.keep_born for r in requests),30)
        for r in requests:
            incoming = r.legs.count('G') if r.order=='QCD' else int(r.legs[0].startswith('W'))
            self.assertEqual(r.sectors,2+incoming)
            self.assertEqual(r.beam_map is not None,incoming>0)

    def test_massive_internal_quark_rule(self):
        for mode, count, expected in [('massive',160,16), ('gluon',60,20)]:
            requests = [report.Request(mode,i) for i in range(count)]
            selected = [r for r in requests if quark_r2.required(r.legs, r.order)]
            self.assertEqual(len(selected), expected)
            self.assertTrue(all(r.order == 'QCD' and r.legs[-1].lower() in 'udcs'
                                for r in selected))
        # A minimal UFO fixture. The native W pair exchanges the partner
        # quark. A nonzero scalar insertion with the wrong flavor must fail.
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            model = work/'MG/models/EWR2'
            model.mkdir(parents=True)
            (model/'CT_couplings.py').write_text('\n\n'.join(
                f"R2_QQ{q}=Coupling(name='R2_QQ{q}',value=2*M{q.upper()})" for q in 'tb'))
            vertices = []
            for q in 'tbudcs':
                k = 'V_R2'+q.upper()*2
                l = ', L.R2_QQ_2' if q in 'tb' else ''
                c = ',(0,1,0):C.R2_QQ'+q if q in 'tb' else ''
                vertices.append(f"{k}=CTVertex(name='{k}',particles=[P.{q}],"
                                f"lorentz=[L.R2_QQ_1{l}],couplings={{(0,0,0):C.R2_QQq{c}}})")
            (model/'CT_vertices.py').write_text('\n\n'.join(vertices))
            export = work/'ref'
            sub = export/'SubProcesses/P0_wpwm_ccx/V0_wpwm_ccx'
            sub.mkdir(parents=True)
            for prefix in ('','mp_'):
                (sub/(prefix+'helas_calls_ampb_1.f')).write_text(
                    '      CALL '+prefix.upper()+'R2_QQ_1_R2_QQ_2_0(W,R2_QQQ,R2_QQS,A)')
            args = work, export, ('W+','W-','c','C')
            with self.assertRaises(ValueError):
                quark_r2.verify(*args)
            quark_r2.extend(work/'MG')
            quark_r2.verify(*args)
            with self.assertRaises(ValueError):
                quark_r2.extend(work/'MG')
            path = sub/'mp_helas_calls_ampb_1.f'
            path.write_text(path.read_text().replace('R2_QQS','R2_QQC'))
            with self.assertRaises(ValueError):
                quark_r2.verify(*args)

    def test_all_quark_orders(self):
        requests = [report.Request('quarks',i) for i in range(27)]
        with (HERE.parent/'radiation-rates.tsv').open() as f:
            expected = {r['process'] for r in csv.DictReader(f, delimiter='\t')
                        if r['group'] in ('quarkpair','quarkcurrent')}
        self.assertEqual({r.name for r in requests},expected)
        self.assertTrue(all(r.order=='QED QCD' and r.sectors==8 for r in requests))
        self.assertEqual(sum(r.group=='charged' for r in requests),6)

    def test_virtual_replay_order_and_scan(self):
        probe = runpy.run_path(str(HERE/'ew-point.py'))
        lookup = dict(probe['lookup']())
        for beam,first,swapped in [('wpa','vmmup','mupvm'), ('wma','vexem','emvex')]:
            self.assertEqual(lookup[beam, first], lookup[beam, swapped])
        with tempfile.TemporaryDirectory() as tmp:
            sample = Path(tmp)/'virtual.csv'
            header = 'process,field,energy,cosine,mu,born,ew_single,ew_finite,qcd_single,qcd_finite\n'
            row = 'W-A,Ne,500,.3,91,1.,0.02,-0.5,0.,0.\n'
            sample.write_text(header+row)
            args = sample,'W-A','Ne','QED'
            point, = probe['scan_points'](*args)
            self.assertEqual((point['ir_re'],point['re']),('0.02','-0.5'))
            with self.assertRaises(ValueError):
                probe['scan_points'](sample,'W+A','ne','QED')
            sample.write_text(header+2*row)
            with self.assertRaises(ValueError):
                probe['scan_points'](*args)

    def test_native_daughter_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            sub = folder/'SubProcesses'
            proc = sub/'P0_wma_dux'
            virt = proc/'V0_wma_dux'
            virt.mkdir(parents=True)
            for f in [proc/'born.f',proc/'matrix_1.f',virt/'loop_matrix.f']:
                f.write_text('C     Process: w- a > d u~ QCD<=1 QED<=2')
            path = sub/'BinothLHA.f'
            path.write_text('      call os_ew_shift(p,qes2,os_tree,os_ct)')
            report.massive.align_counterterm(folder, ('W-','A','U','d'))
            self.assertIn('p(:,(/1,2,4,3/))',path.read_text())
            (proc/'born.f').write_text('C     Process: w- a > u~ d QCD<=1 QED<=2')
            with self.assertRaises(ValueError):
                report.massive.ordering(folder, ('W-','A','U','d'))

    def test_reject_unlinked_cut(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder/'SubProcesses').mkdir()
            path = folder/'SubProcesses/dummy_fct.f'
            source = (HERE/'veto.f').read_text()
            path.write_text(source.replace('0.02d0','0.12d0'))
            with self.assertRaises(ValueError):
                report.integrate.check_measurement(folder,source)
            path.write_text(source.upper())
            report.integrate.check_measurement(folder,source)

    def test_signed_total(self):
        req = [report.Request('neutral',i) for i in (0,1)]
        data = [dict(process=r.name,order=r.order,born=r.keep_born,seed=100+i,
                     signed_pb=[1.,-3.][i],error_pb=[.3,.4][i]) for i,r in enumerate(req)]
        self.assertEqual(report.combine(req,data),(-2.,.5))
        for key,value in [('process','other'),('order','QCD'),('born',True),('seed',100)]:
            with self.assertRaises(ValueError):
                report.combine(req,[data[0],dict(data[1],**{key:value})])
        with self.assertRaises(ValueError):
            report.combine(req,data[:1])

    def test_cuttools_both_paths(self):
        threshold = report.integrate.ew._massive.resolve_threshold
        src = ''.join('   if (nprop.ge.1) call '+name+'\n' for name in ['getaloop','get_mp_aloop'])
        self.assertEqual(threshold(src).count('call olo_onshell(1d-9)'),2)
        with self.assertRaises(ValueError):
            threshold(src.splitlines(keepends=True)[0])

    def test_missing_host_not_a_zero(self):
        req = report.Request('neutral',12)
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            with self.assertRaises(FileNotFoundError):
                report.compare(req,folder,1.,.1)
            (folder/'inputs.json').write_text(json.dumps({'status':'unavailable'}))
            with self.assertRaises(ValueError):
                report.compare(req,folder,1.,.1)


if __name__=='__main__':
    unittest.main()
