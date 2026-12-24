#!/usr/bin/env python3
"""Estimate the size of a veto logarithm relative to the independent Born.

This is a diagnostic. No local variation, generated amplitude, native
weight or acceptance test is modified. The single-emission estimate
drops angular correlations, finite terms and higher orders.
"""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile

from rates import Request, TASKS, report
from paired import TASKS as PAIRED
from check_shifts import PROGRAM
from spacelike import routine,terms

ENERGY = 500.
CUT = .8
SOFT = .04
PB_GEV2 = 389379338.


def born(binary,legs,intervals):
    ma,mb = [float(terms.external(x.lower())[0]) for x in legs[:2]]
    en = (ENERGY**2+ma**2-mb**2)/(2*ENERGY)
    q = math.sqrt(en**2-ma**2)
    weights,lines = [],[]
    for i in range(intervals+1):
        z = -CUT+2*CUT*i/intervals
        x = q*math.sqrt(1-z*z)
        p = [en,0,0,q,ENERGY-en,0,0,-q,en,x,0,q*z,ENERGY-en,-x,0,-q*z]
        weights.append(1 if i in (0,intervals) else 4 if i%2 else 2)
        lines.append(' '.join(map(str,[float(terms.weak.mz)**2,float(terms.GS),*p])))
    rows = subprocess.check_output([binary],text=True,input='\n'.join(lines)+'\n').splitlines()
    values = [float(row.split()[0]) for row in rows]
    if len(values)!=len(weights) or not all(math.isfinite(b) and b>=0 for b in values):
        raise ValueError('Invalid Born weight')
    angular = math.fsum(w*b for w,b in zip(weights,values))*2*CUT/(3*intervals)
    # Elastic kinematics cancels the momentum ratio. The compiled spin sum
    # already includes the 1/2 only for identical final-state particles.
    return angular*PB_GEV2/(32*math.pi*ENERGY**2)


def veto_estimate(legs):
    total = 0.
    for field in legs:
        m,q = terms.external(field.lower())[:2]
        prefactor = (4*float(terms.GS)**2/3+(float(q)*float(terms.weak.e))**2)/(4*math.pi**2)
        total += prefactor*(2*math.log(ENERGY/float(m))-1)*(math.log(1/SOFT)-.75)
    return 1-total


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--paired',action='store_true')
    p.add_argument('--index',type=int,required=True)
    p.add_argument('--intervals',type=int,default=1024)
    p.add_argument('--work',type=Path,help='Optional completed native JOB/INDEX project to audit')
    args = p.parse_args()
    tasks = PAIRED if args.paired else TASKS
    if not 0<=args.index<len(tasks) or args.intervals<8 or args.intervals%4:
        p.error('Use a listed index and a multiple of four angular intervals (at least eight)')
    req = Request(args.index,tasks)
    with tempfile.TemporaryDirectory() as scratch:
        path = Path(scratch)
        source,binary = path/'probe.f',path/'probe'
        source.write_text(PROGRAM+routine(req.legs))
        subprocess.run(['gfortran','-O0',source,'-o',binary],check=True)
        coarse = born(binary,req.legs,args.intervals//2)
        fine = born(binary,req.legs,args.intervals)
    result = dict(process=req.name,intervals=args.intervals,born_pb=fine,
                  coarse_born_pb=coarse,veto_log_estimate_over_born=veto_estimate(req.legs))
    if args.work:
        row = report.audit.audit(args.work.resolve(),req)
        result.update(signed_total_pb=row['signed_pb'],error_pb=row['error_pb'],
                      correction_pb=row['signed_pb']-fine,
                      total_over_born=row['signed_pb']/fine)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
