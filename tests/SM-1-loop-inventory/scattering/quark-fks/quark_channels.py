"""Elastic mixed-quark channels without weak-partner or identical exchange."""
from itertools import combinations, product


def channels():
    for left,right in combinations(('ud','cs','tb'),2):
        for a,b in product(left,right):
            for x,y in product((a,a.upper()),(b.upper(),b)):
                yield x,y,x,y
