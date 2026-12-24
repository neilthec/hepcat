"""Counterterms and soft matrices in the crossed color basis."""
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'checks/quark-pair-madloop'))
import quark_terms as qt
from quark_terms import mp,spinor,external,Tree


@lru_cache(None)
def projected(beam,field,energy,cosine,spin):
    """Build columns with the physical scattering directions and charges."""
    a,b=beam.lower(),field.lower()
    m,n=(external(f)[0] for f in (a,b))
    E,z=mp.mpf(energy),mp.mpf(cosine)
    Ei=(E**2+m*m-n*n)/(2*E)
    k=mp.sqrt((Ei-m)*(Ei+m))
    def pair(i,label,e,mass):
        large=mp.sqrt(e+k)
        def state(j,u):
            c,d=mp.sqrt((1+u)/2),mp.sqrt((1-u)/2)
            if bool(i)!=label.isupper():
                c,d=-d,c
            return spinor(spin[j],label.isupper(),c,d,large,mass/large)
        start,last=state(i,1),state(i+2,z)
        return (start,last) if label.isupper() else (last,start)
    t=-2*k*k*(1-z)
    x,y=pair(0,beam,Ei,m)
    u,v=pair(1,field,E-Ei,n)
    tree=qt.neutral(a,b,t,x,y,u,v)
    singlet,octet=Tree(),Tree()
    singlet.add(tree,1,0)
    octet.add(tree,0,1)
    if a==b or (a,b) in (('u','d'),('c','s'),('t','b')):
        k=E**2 if beam.isupper()!=field.isupper() else 2*(m*m+n*n)-E**2-t
        other=(qt.neutral(a,b,k,u,y,x,v) if a==b else
               qt.charged((a,b,a,b),k,u,y,x,v))
        singlet.add(other,-qt.THIRD,-4*qt.THIRD**2)
        octet.add(other,-2,qt.THIRD)
    return singlet,octet


@lru_cache(None)
def dipoles(beam,field,energy,cosine):
    m,Q=external(beam.lower())[:2]
    n,R=external(field.lower())[:2]
    E,z=mp.mpf(energy),mp.mpf(cosine)
    Ei=(E**2+m*m-n*n)/(2*E)
    delta=(Ei-m)*(Ei+m)*(1-z)
    product=(E**2-m*m-n*n)/2
    def cusp(c,timelike=False):
        theta=mp.acosh(c)
        return (theta-1j*mp.pi*timelike)/mp.tanh(theta)-1
    A,B=cusp(1+delta/m**2),cusp(1+delta/n**2)
    same=2*cusp(product/(m*n),True)
    opposite=2*cusp((product-delta)/(m*n))
    if beam.isupper()==field.isupper():
        same,opposite=opposite,same
    qed=Q*Q*A+R*R*B+Q*R*(same-opposite)
    direct=A+B
    return tuple(map(complex,(qt.weak.e**2*qed/(4*mp.pi**2),
            qt.g2/(4*mp.pi**2)*4*direct/3,
            qt.g2/(4*mp.pi**2)*(same-opposite),
            qt.g2/(4*mp.pi**2)*(-direct/6+7*same/6+opposite/3))))


def variations(beam,field,energy,cosine,spin,scale,missing):
    trees=projected(beam,field,energy,cosine,spin)
    born,local=qt.shift_terms(qt.interference_terms(trees),scale,missing)
    poles=qt.project_poles(*trees,*dipoles(beam,field,energy,cosine))
    return born,local,poles
