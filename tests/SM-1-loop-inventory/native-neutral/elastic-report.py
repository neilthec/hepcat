#!/usr/bin/env python3
"""Audit a native gluon dijet integration and the two signed HEPCAT surveys."""
import argparse
import json
import math
from pathlib import Path
import re
import runpy

from elastic_run import HERE, check_measurement, ew_isr, gluon_beams, measure
from elastic_ct import routine
import report
from report import audit, check


class Dijet(report.Request):
    """Three MadFKS sectors. Interchanging the two final gluons is redundant."""
    def __init__(self,asymmetric=False):
        self.mode='dijet'
        self.command='g g > g g QCD=2 QED=0 [QCD]'
        self.legs=('G',)*4
        self.order='QCD'
        self.name='G G -> G G'
        self.sectors=3
        self.factor=1
        self.keep_born=True
        self.project_pair=ew_isr.project_pair
        self.stable_soft=ew_isr.stable_soft
        self.beam_map=lambda folder,exponent:gluon_beams.patch(folder)
        self.asymmetric=asymmetric

    def verify_export(self, folder, proc, setting):
        source=measure(self.asymmetric)
        check((folder/'Cards/tagged.f').read_text()==source,'Unexpected dijet definition')
        check_measurement(folder,source)
        check(float(setting('etaj'))==-1.,'Unexpected rapidity cut')
        fks=(proc/'fks_info.inc').read_text()
        for key,expected in [('I',[5,5,5]),('J',[1,2,4])]:
            line=audit.match('DATA FKS_'+key+r'_D\s*/([^/]+)/',fks)
            check(list(map(int,line.split(',')))==expected,'Unexpected gluon sister '+key)
        denom=audit.match(r'DATA IDEN_VALUES\s*/([^/]+)/',(proc/'born.f').read_text())
        check(list(map(int,denom.split(',')))==[512]*3,'Spin, color or final pair averaging')
        path=folder/'SubProcesses/BinothLHA.f'
        driver=path.read_text()
        check(routine() in driver and 'os_tree=os_tree*(g/1.117d0)**4/2d0' in driver
              and 'os_ct=os_ct*(g/1.117d0)**6/2d0' in driver,'Wrong local gluon terms')
        check((folder/'test_ME_input.txt').read_text().split()[:6]==['2','-2','-2','100','100','0'],
              'Expected the MG soft and collinear test settings')
        text=(proc/'test_ME.log').read_text()
        for scope in ('Sum of all orders:',r'Split-order\s+2: QCD:\s*6; QED:\s*0;'):
            trials=re.findall(scope+r'\s+(Soft|Collinear) test\s+(\d+) PASSED\. Fraction of failures: ([0-9.]+)',text)
            check([(t,j) for t,j,_ in trials]==[(t,j) for j in '123' for t in ('Soft','Collinear')],
                  'Unsuccessful or incomplete native limit checks')
        failures=[tuple(map(int,s.split())) for s in re.findall(r'Failures:([^\n]+)',text)]
        check(len(failures)==6 and all(row==(round(float(t[2])*100),0,row[0])
                                        for row,t in zip(failures,trials)),
              'Inconsistent soft/collinear tests')
        self.failures=[x[0] for x in failures]


def compare(host,req,order):
    radiation=runpy.run_path(str(HERE.parent/'radiation-report.py'))
    data=json.loads((host/'inputs.json').read_text())
    name=radiation['process'](data,'G G G G')
    radiation['benchmark_inputs'](data)
    lead,second,radius=(100,60,.6) if req.asymmetric else (150,150,.4)
    check(name==req.name and data['provider']=='four_gluon' and data['energy_GeV']==500 and
          data['jet_radius']==radius and not data.get('count_jets',False) and
          math.isclose(data.get('second_jet_fraction',1),second/lead,rel_tol=1e-12) and
          math.isclose(250*math.sqrt(1-data['abs_cos_max']**2),lead,rel_tol=1e-12),
          'Different jet selections')
    radiation['check_jet_resolution'](data['abs_cos_max'], data['soft_slicing'],
                                      data['collinear_slicing'],data['jet_radius'])
    out=dict(process=name,group='fourgluon',native_pb=order['signed_pb'],
             native_error_pb=order['error_pb'],host_job=host.parent.name)
    radiation['host_rates'](host,out)
    radiation['signed_components'](host,data,out)
    for key in report.HOSTS:
        out[key+'_pull']=(out[key+'_pb']-order['signed_pb'])/math.hypot(
            out[key+'_error_pb'],order['error_pb'])
    out['status']='review' if any(abs(out[k+'_pull'])>3 for k in report.HOSTS) else 'compared'
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path,help='Native work directory containing refGG')
    parser.add_argument('--hosts',type=Path,required=True,help='Export directory with inputs.json and rates.tsv')
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--asymmetric',action='store_true')
    args=parser.parse_args()
    req=Dijet(args.asymmetric)
    row=audit.audit(args.work,req)
    row.update(run=args.work.name,collinear_pass=3,soft_trials=300,collinear_trials=300,
               soft_misses=sum(req.failures[::2]),collinear_misses=sum(req.failures[1::2]))
    out=compare(args.hosts,req,row)
    args.output.mkdir(exist_ok=True,parents=True)
    report.table(args.output/'orders.tsv',[row])
    report.table(args.output/'comparison.tsv',[out])
    print(row)
    print(out)
    if out['status']!='compared':
        raise SystemExit('Inspect the cross sections')
