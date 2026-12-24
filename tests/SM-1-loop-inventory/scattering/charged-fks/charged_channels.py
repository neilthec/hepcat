"""Distinct charged lepton and fermion beams, ordered by species and charge."""
from itertools import combinations, product


def channels():
    for a,b in (*combinations('eml',2), *product('eml','udcstb')):
        for x,y in product((a,a.upper()),(b.upper(),b)):
            yield x,y,x,y
