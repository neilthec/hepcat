"""Direct q qbar to leptons at the energy and cuts of an exported survey."""
from pathlib import Path
import sys
import madloop as ml

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import direct_sampler


def project(data):
    legs=tuple(data['legs'])
    matches=[i for i,task in enumerate(ml.TASKS) if legs in task]
    if (data['provider']!='quark_leptons' or len(matches)!=1 or
            data['channel']!=legs[0] or not data['real_gluon']):
        raise ValueError('Expected a physical quark pair annihilating to leptons')
    return matches[0],legs


def survey(request,q,qbar,grid):
    index,legs=request
    if (q,qbar)!=legs[:2]:
        raise ValueError('Incoming quarks changed')
    ml.generate(index)
    folder=ml.compile_probe(index)
    for point,rows in ml.combine(index,folder,legs,1,grid):
        b,p,_,f,_,r,_,g,_=rows[()]
        yield b,p,f,r,g,-4*b/3,0.,0.,0.,0.,0.


if __name__=='__main__':
    direct_sampler.run(ml.v,project,survey,inverse_pole=False)
