"""Survey the incoming-gluon transfer with the actual beam masses and angles."""
from pathlib import Path
import sys
import madloop as ml

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import direct_sampler


def project(data):
    legs=tuple(data['legs'])
    indices=[i for i,group in enumerate(ml.TASKS) if legs in group]
    if (data['provider']!='gluon_quark' or len(indices)!=1 or not data['real_gluon']
            or legs[0]!='G' or 'G' in legs[2:] or data['channel']!='G_'+legs[2]):
        raise ValueError('Require an incident gluon, a quark line and no final gluon')
    return indices[0],legs


def projection(row):
    b,p,_,f,_,r,_,g,_,double,_=row
    # All three colored legs belong to the same tensor. The outgoing
    # charge operators add to zero. T_G^2=3 and T_q^2=T_qbar^2=4/3.
    return b,p,f,r,g,double,-1.5*b,0.,-1.5*b,0.,b/6,0.


def survey(request,beam,field,grid):
    index,legs=request
    if (beam,field)!=legs[:2]:
        raise ValueError('Incoming legs changed')
    ml.generate(index)
    folder=ml.compile_probe(index)
    for point,rows,raw in ml.combine(index,folder,legs,1,grid):
        yield projection(rows[()])


if __name__=='__main__':
    direct_sampler.run(ml.v,project,survey,inverse_pole=False,gluon_beam=True)
