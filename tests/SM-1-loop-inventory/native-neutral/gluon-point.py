#!/usr/bin/env python3
"""Replay each native gluon-beam export at the standalone MadLoop points."""
import argparse
import csv
from pathlib import Path
import runpy
import shutil
import sys
import tempfile

from gluon_fks import TASKS, fks, gluon_ct

HERE=Path(__file__).resolve().parent
PROBE=runpy.run_path(str(HERE/'elastic-point.py'))


def references(legs,order):
    beam=''.join(legs[:2])
    field=legs[2]
    table={'QCD':'qcd-averaged.csv','QED':'ew-averaged.csv'}[order]
    with (gluon_ct.op.HERE/table).open() as stream:
        rows=[r for r in csv.DictReader(stream) if (r['process'],r['field'])==(beam,field)]
    first=400. if field=='t' and beam[0]!='W' else 300.
    if len(rows)!=3 or {(float(r['energy']),float(r['cosine'])) for r in rows}!={
            (first,.3),(500.,-.4),(800.,.27)}:
        raise ValueError('Incomplete standalone point grid')
    return rows


def replay(original,qp):
    index=int(original.name.removeprefix('ref'))
    legs,cut,order=TASKS[index]
    beam=''.join(legs[:2])
    field=legs[2]
    slots=fks.ordering(original,legs)
    source=gluon_ct.routine(field,beam,order)
    with tempfile.TemporaryDirectory(prefix='gluon-point-') as tmp:
        folder=Path(tmp)
        for name in ('SubProcesses','Source','Cards','lib'):
            shutil.copytree(original/name,folder/name,symlinks=True,ignore=shutil.ignore_patterns('all_G*'))
        sub,=(folder/'SubProcesses').glob('P0_*')
        if source not in (sub/'BinothLHA.f').read_text():
            raise ValueError('Different gluon counterterms')
        try:
            PROBE['DRIVER']['build'](sub,qp,gs=float(gluon_ct.op.GS))
            for row in references(legs,order):
                # If MadGraph put the other member of the pair first, its
                # direction is the negative of the original tagged one.
                actual=row if slots[2]==3 else dict(row,cosine=str(-float(row['cosine'])))
                _,_,status,*errors=PROBE['point'](sub,actual,qp,divisor=1)
                print(index,beam,field,order,row['energy'],row['cosine'],row['mu'],
                      status,*errors,sep='\t',flush=True)
        except Exception:
            logs=Path(tempfile.mkdtemp(dir=original.parent,prefix='gluon-point-failed-'))
            for path in sub.glob('ew-point-*.log'):
                shutil.copyfile(path,logs/path.name)
            print('Logs in',logs,file=sys.stderr)
            raise


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('export',type=Path,nargs='+',help='Completed refN directories from gluon_fks.py')
    p.add_argument('--qp',action='store_true')
    args=p.parse_args()
    print('index','beam','field','order','energy','cosine','mu','status','born_error',
          'double_error','single_error','finite_error',sep='\t')
    for folder in args.export:
        replay(folder.resolve(strict=True),args.qp)
