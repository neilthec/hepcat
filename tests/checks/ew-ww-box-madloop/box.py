#!/usr/bin/env python3
"""MadLoop projections of the four-point W pair contributions."""
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-ww-outgoing-madloop'))
import outgoing


# In the triangle with the quartic vertex both W bosons meet at one
# corner. In a box, classify the path by the number of internal spinors.
SECTORS = {'one': (21, 4, 1), 'two': (6, 4, 2), 'three': (4, 4, 3), 'contact': (6, 3, 1)}


def filter_for(name):
    _, links, fermions = SECTORS[name]
    return (f'(n=={links})*(loop_pdgs.count(11)+loop_pdgs.count(12)=={fermions})'
            f'*(loop_pdgs.count(22)+loop_pdgs.count(23)+loop_pdgs.count(24)+loop_pdgs.count(25)=={links-fermions})'
            '*(struct_pdgs.count(11)==1)*(struct_pdgs.count(-11)==1)'
            '*(struct_pdgs.count(24)==1)*(struct_pdgs.count(-24)==1)')


if __name__ == '__main__':
    outgoing.run(__doc__, SECTORS, filter_for, SECTORS, 'native-')
