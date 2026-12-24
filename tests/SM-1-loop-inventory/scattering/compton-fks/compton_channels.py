"""Neutral boson transfer with a massive charged fermion in each pair."""
from itertools import product


def channels():
    for a,b in product('AZh',repeat=2):
        for field in 'emludcstb':
            for x in (field,field.upper()):
                yield a,x,b,x
