"""Compare real-pole projections before and after the absorptive transfer."""
from contextlib import contextmanager
from collections import defaultdict
import csv
from math import isfinite


@contextmanager
def comparison(keys,components,filename='longitudinal'):
    """Enforce exact invariance of tree, poles and real terms in every spin."""
    detail = keys+'h1 h2 h3 h4'.split()
    stats = defaultdict(lambda:[0]+[0.]*len(components))
    with open(filename+'.csv','w') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(detail+['raw_'+k for k in components]+components)

        def check(meta,raw,projected):
            if set(raw)!=set(projected):
                raise ValueError('Missing projection')
            for spin in raw:
                n = len(components)
                v,u = raw[spin][:n],projected[spin][:n]
                if not all(map(isfinite,v+u)) or v[:-1]!=u[:-1]:
                    raise ValueError('Absorptive shift changed tree, poles or real part')
                w.writerow([*meta,*spin,*v,*u])
                a = stats[tuple(meta)]
                a[0] += 1
                for j,(x,y) in enumerate(zip(v,u),1):
                    a[j] = max(a[j],abs(x-y))
        yield check

    with open(filename+'-checks.csv','w') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(keys+['spins']+['max_abs_'+k for k in components])
        for k,v in stats.items():
            w.writerow([*k,*v])
