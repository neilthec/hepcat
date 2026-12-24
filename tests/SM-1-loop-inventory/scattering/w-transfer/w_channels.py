"""Charged-boson scattering orders beyond the seven production-channel representatives."""
from functools import lru_cache
from itertools import product

NEUTRALS=('A','Z','h')
PAIR=('W+','W-')
BOSONS=('A','W+','W-','Z','h')
INDEX={b:i for i,b in enumerate(BOSONS)}


def incoming(legs):
    flip={'W+':'W-','W-':'W+'}
    return (*legs[:2],*(flip.get(x,x) for x in legs[2:]))


def channels():
    for a,b in product(NEUTRALS,repeat=2):
        for w in PAIR:
            yield (*sorted((a,w),key=INDEX.get),*sorted((b,w),key=INDEX.get))
    for a,b in product(NEUTRALS,repeat=2):
        if INDEX[a]<=INDEX[b]:
            yield (*PAIR,a,b)
    for w in PAIR:
        yield (w,)*4


@lru_cache(None)
def process(legs):
    if len(legs)!=4 or any(x not in BOSONS for x in legs):
        raise ValueError("Expected exactly four known bosons")
    # The subtraction formula uses two neutral fields in ascending order
    # and the slots of the outgoing W+ and W- in the production channel.
    neutrals=sorted((i for i,f in enumerate(legs) if f in NEUTRALS),
                    key=lambda i:INDEX[legs[i]])
    charged=[i for i in range(4) if i not in neutrals]
    positive=[i for i in charged if (legs[i]=='W+')==(i<2)]
    negative=[i for i in charged if i not in positive]
    if len(positive)!=len(negative) or len(positive) not in (1,2):
        raise ValueError('Invalid external W charges')
    slots=tuple(neutrals+negative+positive if neutrals else
                [positive[0],negative[0],negative[1],positive[1]])
    fields=''.join(x[0] for x in legs)
    key=''.join(fields[i] for i in slots)
    return fields,key,slots
