"""Charged vector scattering. Put the boson first in both pairs."""
DOUBLETS = (('ne','e'),('nm','m'),('nl','l'),('u','d'),('c','s'),('t','b'))


def channels():
    for w in ('W+','W-'):
        for upper,lower in DOUBLETS:
            a,b = (lower,upper) if w=='W+' else (upper,lower)
            for x,y in ((a,b),(b.capitalize(),a.capitalize())):
                for neutral in 'AZh':
                    yield w,x,neutral,y
                    yield neutral,y,w,x
            for field in (upper,lower,upper.capitalize(),lower.capitalize()):
                yield w,field,w,field
