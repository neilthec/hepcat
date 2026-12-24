"""Quark transfer reactions in physical beam order."""
from itertools import combinations, product


def projects():
    for slot in ("ut","ub","dt","db","tb","tt","bb"):
        for anti_a,anti_b in product((False,True),(True,False)):
            if slot[0]==slot[1] and anti_a!=anti_b:
                continue
            legs=slot[0]+('~' if anti_a else '')+' '+slot[1]+('~' if anti_b else '')
            yield slot,anti_a,anti_b,legs+' > '+legs


TASKS=list(projects())


def channels(index):
    slot,first,second,_=TASKS[index]
    generations=('ud','cs','tb')
    if slot[0] in 'tb':
        pairs=((a,a) for a in generations)
        order='tb'
    else:
        pairs=combinations(generations,2)
        order='ud'
    for a,b in pairs:
        x,y=a[order.index(slot[0])],b['tb'.index(slot[1])]
        yield (x.upper() if first else x),(y.upper() if second else y)
