#!/usr/bin/env python3
"""Independent MadFKS and MadLoop for same-charge identical lepton beams."""
import re

from elastic_rate import execute, fks, shift
from identical_channels import channels

TASKS = [(legs,'QED') for legs in channels()]


def variation(beam,field,order):
    return shift(beam,field,order,identical=True)


def denominator(folder,legs):
    """Native IDEN includes a single 2! with the two incident spin averages."""
    if len(set(legs))!=1:
        raise ValueError('Expected identical charged leptons')
    sub, = (folder/'SubProcesses').glob('P0_*')
    virtual, = sub.glob('V0_*')
    for path in [sub/'born.f',virtual/'loop_matrix.f',sub/'matrix_1.f']:
        groups = re.findall(r'(?mi)^\s+DATA IDEN(?:_VALUES)?\s*/([^/]+)/',path.read_text())
        if not groups or any(int(v)!=8 for group in groups for v in group.split(',')):
            raise ValueError('Unexpected identical-lepton denominator in '+str(path))
    return fks.ordering(folder,legs)


if __name__=='__main__':
    execute(TASKS,channels,variation,denominator,794011,__doc__)
