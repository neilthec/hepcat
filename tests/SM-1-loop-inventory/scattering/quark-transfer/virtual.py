"""Fresh four-quark MadLoop coefficients and the crossed Born color metric."""
from itertools import product
import math
from pathlib import Path
import sys
import madloop as ml
from terms import projected

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import direct_sampler


def project(data):
    a,b,c,d=data['legs']
    matches=[i for i in range(len(ml.TASKS)) if (a,b) in ml.channels(i)]
    if (data['provider']!='quark_pair' or len(matches)!=1 or (a,b)!=(c,d)
            or data['channel']!=a or not data['real_gluon']):
        raise ValueError('Expected elastic quark transfer in physical order')
    return matches[0]


def colors(a,b,point,born):
    direct=unlike=like=norm=0.
    for spin in product((-1,1),repeat=4):
        s,o=(float(t.ew+t.gg) for t in projected(a,b,*point,spin))
        # In the transfer basis legs 1,3 and 2,4 are paired directly.
        direct+=-12*s*s+o*o/3
        unlike+=-4*s*o-7*o*o/3
        like+=4*s*o-2*o*o/3
        norm+=9*s*s+2*o*o
    if not math.isclose(norm/36,born,rel_tol=1.e-9):
        raise ValueError('Quark transfer projection disagrees with the MadLoop Born term')
    x,y=(like,unlike) if a.isupper()==b.isupper() else (unlike,like)
    return [v/36 for v in (x,direct,y,y,direct,x)]


def survey(index,a,b,grid):
    ml.GRID[:]=grid
    ml.generate(index)
    slot,_,_,legs=ml.TASKS[index]
    folder=ml.qp.compile_probe('quark'+str(index),slot,legs,2 if a==b else 1)
    tables=ml.combine(index,folder,a,b,1)
    for point in grid:
        rows,pole,tree=tables[point]
        if max(pole,tree)>1.e-9:
            raise ValueError('Failed quark transfer Born or pole control')
        avg=rows[()]
        born=math.fsum(avg[:3])
        yield (born,avg[3],avg[5],math.fsum(avg[7:19:4]),math.fsum(avg[9:19:4]),
               *colors(a,b,point,born))


if __name__=='__main__':
    direct_sampler.run(ml.qp,project,survey)
