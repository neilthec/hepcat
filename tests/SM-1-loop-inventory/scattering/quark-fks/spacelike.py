"""Local neutral transfer on oriented quark lines in native MadFKS."""
from pathlib import Path
import sys
from quark_channels import channels
from paired_channels import channels as paired

HERE = Path(__file__).resolve().parent
NEUTRAL = HERE.parents[1]/'native-neutral'
sys.path.insert(0,str(NEUTRAL))
from four_quarks import Expression, Program, Tree, emit_shift, terms


def routine(legs):
    exchange = tuple(legs) in set(paired())
    if not exchange and tuple(legs) not in set(channels()):
        raise ValueError('Expected an allowed elastic quark transfer')
    labels = tuple(f.lower() for f in legs)
    program = Program()
    def column(i):
        # The shared four-quark frame assigns particles to slots 1 and 3
        # and antiparticles to 2 and 4. Reversing a particle assignment
        # flips its right component with the spatial momentum held fixed.
        flip = (i%2==1)!=legs[i-1].islower()
        return [[Expression(program,f'(-w({k},{j},{i}))' if j==2 and flip else f'w({k},{j},{i})')
                 for k in (1,2)] for j in (1,2)]
    a,b,x,y = map(column,range(1,5))
    first = (x,a) if legs[0].islower() else (a,x)
    second = (y,b) if legs[1].islower() else (b,y)
    current = terms.neutral(labels[0],labels[1],Expression(program,'t'),*first,*second)
    singlet,octet = Tree(),Tree()
    singlet.add(current,1,0)
    octet.add(current,0,1)
    if exchange:
        # (row1, col1) and (row2, col2) carry the direct color flow.
        # Swap the rows once, then reproject into the same singlet/octet.
        # The relative minus sign is already included in these coefficients.
        i,j = first
        k,l = second
        transfer = (Expression(program,'s') if legs[0].islower()!=legs[1].islower()
                    else program.save('2*(m(1)**2+m(2)**2)-s-t'))
        crossed = (terms.neutral(labels[0],labels[1],transfer,k,j,i,l)
                   if legs[0]==legs[1] else terms.charged(labels,transfer,k,j,i,l))
        singlet.add(crossed,-terms.THIRD,-4*terms.THIRD**2)
        octet.add(crossed,-2,terms.THIRD)
    text = emit_shift(program,labels,singlet,octet)
    if legs[0]==legs[1]:
        # MadFKS divides both the Born and virtual by a single final 2!.
        if text.count('/36,8)')!=2:
            raise ValueError('Missing spin and color divisor')
        text = text.replace('/36,8)','/72,8)')
    return text
