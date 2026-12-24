"""Fresh polarized Compton coefficients for the optional radiative reference."""
from pathlib import Path
import sys
import madloop as ml
from verify import fields

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import direct_sampler


def project(data):
    a,b,c,d=data['legs']
    matches=[i for i in range(len(ml.TASKS)) if (a+c,b) in fields(i)]
    if (data['provider']!='boson_transfer' or len(matches)!=1 or b!=d or
            data['channel']!=a+'_'+c or data['real_gluon']!=(b.lower() in 'udcstb')):
        raise ValueError('Expected a neutral boson and a massive charged fermion in physical order')
    return matches[0]


def survey(index,boson,field,grid):
    ml.generate(index)
    folder=ml.compile_probe(index)
    for point,rows in ml.combine(index,folder,field,1,grid):
        b,p,_,f,_,q,_,g,_=rows[()]
        c24=-4*b/3 if field.lower() in 'udcstb' else 0.
        yield b,p,f,q,g,0.,0.,0.,0.,c24,0.


if __name__=='__main__':
    direct_sampler.run(ml.v,project,survey)
