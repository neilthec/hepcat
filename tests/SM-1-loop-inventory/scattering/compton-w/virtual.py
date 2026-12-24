"""Fresh W-fermion MadLoop coefficients at the requested beam energy and cuts."""
from pathlib import Path
import sys
import madloop as ml

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import direct_sampler


def project(data):
    legs=tuple(data['legs'])
    matches=[i for i,group in enumerate(ml.TASKS) if legs in group]
    if (data['provider']!='boson_transfer' or len(matches)!=1 or
            data['channel']!=legs[0]+'_'+legs[2] or data['real_gluon']!=ml.colored(matches[0])):
        raise ValueError('Expected a physical W and fermion transfer in the selected order')
    return matches[0]


def survey(index,boson,field,grid):
    ml.generate(index)
    folder=ml.compile_probe(index)
    for point,rows in ml.combine(index,folder,field,1,grid):
        b,p,_,f,_,q,_,g,_=rows[()]
        c24=-4*b/3 if ml.colored(index) else 0.
        yield b,p,f,q,g,0.,0.,0.,0.,c24,0.


if __name__=='__main__':
    # The direct and inverse reactions can have different fermion
    # masses, and WW scattering also has a forward photon exchange.
    direct_sampler.run(ml.v,project,survey,inverse_pole=False)
