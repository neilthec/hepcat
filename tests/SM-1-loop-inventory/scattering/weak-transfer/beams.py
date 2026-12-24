"""Physical order and generation-equivalent charged-transfer projects."""
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'weak-fks'))
from weak_channels import channels, DOUBLETS


def group(legs):
    def fermion(f):
        return next(i for i,pair in enumerate(DOUBLETS) if f.lower() in pair)
    a,b=map(fermion,legs[:2])
    return (0 if b<3 else 1 if a<3 else 2)


def collect():
    observed=list(channels())
    pools=[]
    for family in range(3):
        selected=[p for p in observed if group(p)==family]
        for slot in range(8):
            pools.append(selected[slot::8])
    if (len(set(observed))!=120 or any(len(ps)!=(9 if i//8==1 else 3)
            for i,ps in enumerate(pools))):
        raise ValueError('Expected 120 distinct weak transfers')
    return pools


TASKS=collect()


def spins(legs):
    for h in product((-1,1),repeat=4):
        if all(f.lower()[0]!='n' or s==(1 if f[0].isupper() else -1) for s,f in zip(h,legs)):
            yield h


def initial(legs):
    return (1 if legs[0][0].lower()=='n' else 2)*(1 if legs[1][0].lower()=='n' else 2)


def process(index):
    labels=(('ve','e-'),('vm','mu-')) if index<8 else (('ve','e-'),('t','b')) if index<16 else (('u','d'),('t','b'))
    def convert(f,k):
        doublet,=filter(lambda x:f.lower() in x,DOUBLETS)
        label=labels[k%2][doublet.index(f.lower())]
        if f[0].isupper():
            label=label[:-1]+'+' if label.endswith('-') else label+'~'
        return label
    def reaction(legs):
        return ' '.join(convert(f,k) for k,f in enumerate(legs))
    names={reaction(p) for p in TASKS[index]}
    if len(names)!=1:
        raise ValueError('Inconsistent charge crossing')
    a,b,c,d=names.pop().split()
    return f'{a} {b} > {c} {d}'
