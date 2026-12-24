"""An incident gluon and a massive quark with an identified EW boson."""
from w_channels import channels as charged_channels


def channels():
    # Slot then generation, as for the independent signed gluon grid.
    for slot in zip(*(family(pair) for pair in ('ud','cs','tb'))):
        yield from slot


def family(pair):
    for b in 'AZh':
        for q in pair+pair.upper():
            yield 'G',q,b,q
    for a,x,b,y in charged_channels():
        if a=='A' and x.lower() in pair:
            yield 'G',x,b,y
