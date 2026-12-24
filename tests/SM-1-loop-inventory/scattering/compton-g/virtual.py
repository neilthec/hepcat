"""Fresh physical gluon scattering and quark annihilation projections."""
from itertools import combinations
from pathlib import Path
import sys
import madloop as ml
from terms import color_correlations,coordinates,plane

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import direct_sampler


def project(data):
    legs=tuple(data['legs'])
    if (data['provider']!='gluon_quark' or len(legs)!=4 or not data['real_gluon']
            or bool(data.get('final_gluon'))!=('G' in legs[2:])):
        raise ValueError('Expected a physical quark scattering channel and matching jet flags')
    if 'boson_inverse' in data:
        info=data['boson_inverse']
        src,indices=info['source'],info['indices']
        def crossed(s):
            if s.lower() in tuple('udcsbt'):
                return s.swapcase()
            return {'W+':'W-','W-':'W+'}.get(s,s)
        if (data['channel']!=''.join(src[:2]) or len(src)!=4 or
                sorted(indices)!=[0,1,2,3] or min(indices[:2])<2 or
                tuple(crossed(src[i]) for i in indices)!=legs):
            raise ValueError('Mismatched quark annihilation')
    elif data['channel']!=legs[0]+'_'+legs[2]:
        raise ValueError('Mismatched gluon transfer')
    index,_,_,_=ordering(legs)
    return index,legs


def ordering(legs):
    # The pair-annihilation command accepts either order within each
    # physical pair. A single reversal flips the scattering angle. No
    # incoming leg can be swapped into the final state by this operation.
    for a,b in ((0,0),(0,1),(1,0),(1,1)):
        axes=(a,1-a,2+b,3-b)
        canonical=tuple(legs[i] for i in axes)
        for i,group in enumerate(ml.TASKS):
            if canonical in group:
                return i,canonical,axes,(-1)**(a+b)
    raise ValueError('No direct gluon project with the requested beams and final state')


def color_links(legs,point,born):
    pairs=list(combinations(range(4),2))
    links=dict.fromkeys(pairs,0.)
    # The independent generator basis is [G, G or EW, q, qbar].
    # Cross the color operators into the physical order of the project.
    _,_,(a,b,r,s)=coordinates(legs,*point)
    order=(a,b,r,s) if legs[a]=='G' else (b,a,r,s)
    divisor=ml.colors(legs)*ml.initial(legs)
    for spin in ml.spins(legs):
        coeff=plane(legs,*point,spin)[0]
        for (i,j),x in color_correlations(coeff).items():
            pair=tuple(sorted((order[i],order[j])))
            links[pair]+=float(x)/divisor
    for j,leg in enumerate(legs):
        charge=3 if leg=='G' else 4/3 if leg.lower() in tuple('udcsbt') else 0
        if abs(sum(x for pair,x in links.items() if j in pair)+charge*born)>1.e-9*born:
            raise ValueError('Inconsistent physical color contraction')
    return list(links.values())


def projection(legs,point,row):
    b,p,_,f,_,r,_,g,_,double,_=row
    return b,p,f,r,g,double,*color_links(legs,point,b)


def survey(request,beam,field,grid):
    index,legs=request
    if (beam,field)!=legs[:2]:
        raise ValueError('Incoming legs changed')
    ml.generate(index)
    folder=ml.compile_probe(index)
    _,ordered,axes,sign=ordering(legs)
    points=[(E,sign*z) for E,z in grid]
    pairs=list(combinations(range(4),2))
    for point,rows,raw in ml.combine(index,folder,ordered,1,points):
        values=projection(ordered,point,rows[()])
        links={tuple(sorted((axes[i],axes[j]))):v for (i,j),v in zip(pairs,values[6:])}
        yield [*values[:6],*(links[k] for k in pairs)]


if __name__=='__main__':
    direct_sampler.run(ml.v,project,survey,inverse_pole=False,gluon_beam=True)
