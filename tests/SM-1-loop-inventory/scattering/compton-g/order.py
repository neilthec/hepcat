"""Directed two-quark scattering and annihilation with one or two gluons."""
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'compton-fks'))
from w_channels import channels

GENERATIONS=('ud','cs','tb')
NEUTRALS=('GA','GZ','Gh','AG','ZG','hG','GG')


def rows(pair):
    u,d=pair
    quarks=(u,d,u.upper(),d.upper())
    for a,b in NEUTRALS:
        for q in quarks:
            yield a,q,b,q
    for legs in channels():
        if 'A' in legs and legs[1].lower() in pair:
            yield tuple('G' if x=='A' else x for x in legs)
    for a,b in ('GA','GZ','Gh','GG'):
        for q in (u,d):
            yield q,q.upper(),a,b
    yield u,d.upper(),'W+','G'
    yield u.upper(),d,'W-','G'


def tasks():
    by_generation=[tuple(rows(q)) for q in GENERATIONS]
    if any(len(cases)!=46 for cases in by_generation):
        raise ValueError('Incomplete gluon crossing inventory')
    return list(zip(*by_generation))


TASKS=tasks()


def annihilation(legs):
    return legs[0].lower() in 'udcstb'


def labels(legs):
    a,f,b,g=legs
    return (b+'_'+g,a) if annihilation(legs) else (a+'_'+b,f)


def states(leg):
    if leg=='h':
        return (0,)
    if leg in ('W+','W-','Z'):
        return (-1,0,1)
    return (-1,1)


def spins(legs):
    return product(*map(states,legs))


def initial(legs):
    return len(states(legs[0]))*len(states(legs[1]))


def colors(legs):
    if annihilation(legs):
        return 9
    return 24 if legs[0]=='G' else 3
