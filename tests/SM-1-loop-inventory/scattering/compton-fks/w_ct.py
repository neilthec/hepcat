"""Cross two external legs of the independent local WW or WV variation."""
from compton_ct import HERE,fks
from w_channels import channels

CASES = tuple(channels())
TASKS = [(legs,order) for legs in CASES for order in
         (('QCD','QED') if legs[1].lower() in fks.QUARKS else ('QED',))]


def source(legs):
    """External labels of the all-incoming boson pair for UFO and CT checks."""
    a,x,b,y = legs
    if a==b:
        return 'W+','W-',x.lower(),x.capitalize()
    if a.startswith('W'):
        w,v = a,b
    else:
        w,v = ('W-' if b=='W+' else 'W+'),a
    # The native fusion convention puts the upper doublet member first.
    f,g = (y.lower(),x.capitalize()) if x.islower() else (x.lower(),y.capitalize())
    return (w,v,f,g) if w=='W+' else (w,v,g,f)


def variation(legs,order,first=3):
    if (tuple(legs),order) not in TASKS or first not in (3,4):
        raise ValueError('Expected a charged vector crossing')
    w,v,f,g = source(legs)
    base = fks.ew.routine(f,w+v,order)
    return assemble(base,legs,first,w)


def assemble(base,legs,first,w):
    start = base.index('      integer, parameter :: orientation=')
    end = base.index('      pa=real(p(:,1)',start)
    decl = base[start:end]
    decl += f'      integer, parameter :: first={first}\n'
    decl += f'      integer, parameter :: lead={1 if legs[0]==w else 2}\n'
    decl += '      logical, parameter :: particle='+('.true.' if legs[1].islower() else '.false.')
    start = base.index('      real*16 function dot')
    return (HERE/'w-compton.f').read_text().replace('@INPUTS@',decl).replace(
        '@TERMS@',base[start:].rstrip())
