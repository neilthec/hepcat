"""Physical charge-changing transfer between different weak doublets."""
from itertools import combinations, product

DOUBLETS = (('ne','e'),('nm','m'),('nl','l'),('u','d'),('c','s'),('t','b'))


def channels():
    states = [pair+tuple(x.capitalize() for x in pair) for pair in DOUBLETS]
    for first,second in combinations(states,2):
        for i,j in product(range(4),repeat=2):
            if (i in (0,3)) != (j in (0,3)):
                yield first[i],second[j],first[i^1],second[j^1]
