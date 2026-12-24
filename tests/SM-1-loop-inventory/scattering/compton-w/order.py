"""Physical W Compton beams and active external spins in direct order."""
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'compton-fks'))
from w_channels import channels

rows=list(channels())
TASKS=[tuple(rows[start+16*k+j] for k in range(3))
       for start in (0,48,96,144) for j in range(16)]


def fields_w(index):
    for a,f,b,g in TASKS[index]:
        yield a+'_'+b,f


def states(label,sterile=False):
    if label=='h':
        return (0,)
    if label in ('W+','W-','Z'):
        return (-1,0,1)
    if label[0].lower()=='n' and not sterile:
        return (1,) if label[0]=='N' else (-1,)
    return (-1,1)


def spins(legs,sterile=False):
    return product(*(states(q,sterile) for q in legs))


def initial(legs,sterile=False):
    return len(states(legs[0]))*len(states(legs[1],sterile))
