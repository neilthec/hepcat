"""All inverse neutral-current annihilations with quarks in the beams."""
from itertools import product

LEPTONS=('e','m','l','ne','nm','nl')
QUARKS='udcstb'
GRID=((500,.4),(800,-.27))
HEADER='beam field energy cosine mu h1 h2 h3 h4 born ew_ir_re ew_ir_im ew_re ew_im qcd_ir_re qcd_ir_im qcd_re qcd_im'.split()


def channels():
    for q,f in product(QUARKS,LEPTONS):
        yield q,q.upper(),f,f.capitalize()


def slot(legs):
    return 2*int(legs[0] in 'dsb')+int(legs[2].startswith('n'))


TASKS=[tuple(legs for legs in channels() if slot(legs)==i) for i in range(4)]


def spins(legs):
    final=((-1,),(1,)) if legs[2].startswith('n') else ((-1,1),(-1,1))
    return product((-1,1),(-1,1),*final)
