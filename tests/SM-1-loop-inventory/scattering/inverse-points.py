#!/usr/bin/env python3
"""Run the signed and MadLoop checks and report only the verified inverse pairs."""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import sys

from inverse import ROOT, TASKS, request

GROUPS = ('leptons', 'direct', 'partners', 'charged', 'currents', 'quark-currents')


def group_index(i):
    mode, task = TASKS[i]
    if mode=='current':
        return 'currents' if task[0]=='leptonic' else 'quark-currents'
    if mode=='massive':
        return 'leptons'
    return 'direct' if task[0]=='neutral' else task[0]


def compare(args, group):
    if group=='leptons':
        cmd = [args.build/'test_sm_charged_pair_full',ROOT/'models','--compare-inverse',
               args.tables/'charged-pair-full-reference',args.tables/'leptons']
    elif group=='quark-currents':
        cmd = [args.build/'test_sm_semileptonic_current',ROOT/'models',args.tables,'--inverse']
    elif group=='currents':
        cmd = [args.build/'test_sm_leptonic_current',ROOT/'models',args.tables,'--conjugate']
    else:
        cmd = [args.build/'test_sm_quark_pair',ROOT/'models',args.tables,'inverse-'+group]
    print(' '.join(map(str,cmd)),file=sys.stderr,flush=True)
    done = subprocess.run(cmd, stdout=subprocess.PIPE, text=True)
    print(done.stdout,file=sys.stderr,flush=True)
    done.check_returncode()
    def pair(r):
        if group=='currents':
            return tuple(f.upper() for f in r.legs[1::2])
        if group=='quark-currents':
            return r.legs[0],r.legs[3].swapcase()
        return tuple(r.legs[::2])
    required = {pair(request(i)):request(i).name
                for i in range(len(TASKS)) if group_index(i)==group}
    expected = {'currents':'16','quark-currents':'32'}.get(group,'64')
    result = []
    for line in done.stdout.splitlines():
        if not line.startswith('Verified pair '):
            continue
        _, _, beam, field, raw, fixed, avg = line.split()
        error = float(raw)
        if not (math.isfinite(error) and 0<=error<2e-10 and fixed==expected and avg=='4'):
            raise ValueError('Unexpected inverse grid result '+line)
        result.append(dict(process=required.pop((beam,field)), status='compared',
                           max_scaled_error=error, fixed_spin_count=int(fixed),
                           average_count=int(avg)))
    if required:
        raise ValueError('Missing inverse grids '+str(required))
    return result


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--build',type=Path,required=True)
    p.add_argument('--tables',type=Path,required=True)
    p.add_argument('--group',choices=GROUPS,action='append')
    args=p.parse_args()
    selected=args.group or GROUPS
    if len(set(selected))!=len(selected):
        p.error('Select each group once')
    rows = [row for group in selected for row in compare(args,group)]
    out=csv.DictWriter(sys.stdout,fieldnames=rows[0].keys(),delimiter='\t',lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
