"""Elastic weak partners and same-charge, identical quarks."""
from itertools import product


def channels():
    for a,b in ('ud','cs','tb'):
        for x,y in product((a,a.upper()),(b.upper(),b)):
            yield x,y,x,y
        for x in (a,a.upper(),b,b.upper()):
            yield (x,)*4
