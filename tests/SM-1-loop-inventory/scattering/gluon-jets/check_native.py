#!/usr/bin/env python3
"""Compile each local variation and compare three points to the fixed-spin projection."""
from pathlib import Path
import runpy
import sys
import tempfile

import jet_ct as ct
import check_vectors


def verify(indices):
    path = ct.HERE.parent/'compton-g'
    sys.path.insert(0,str(path))
    ref = runpy.run_path(str(path/'terms.py'))
    project = ref['variations']
    missing = sum(ref['weak'].fermions[q][0]**2 for q in 'udcs')
    def averaged(legs,energy,z,h,s):
        tree,parts,_,r2,_ = project(legs,energy,z,h,s,missing)
        d = 2 if legs[2]==legs[3] else 1
        return tree/d,[(pole/d,(finite+(r2 if i else 0))/d)
                        for i,(pole,finite) in enumerate(parts)]
    ref['variations'] = averaged
    with tempfile.TemporaryDirectory() as work:
        for i in indices:
            legs,order = ct.TASKS[i]
            yield from check_vectors.check(Path(work),legs,order,3+(i%2),ct,ref,ct.ORDER,True)


if __name__=='__main__':
    indices = list(map(int,sys.argv[1:])) or range(len(ct.TASKS))
    errors = list(verify(indices))
    if len(errors)!=3*len(indices):
        raise ValueError('Incomplete comparison')
    print(len(errors),'assembled probe points, maximum residual / Born',max(errors))
