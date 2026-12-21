"""Massive on-shell subtractions from the independent validation modules."""
from functools import lru_cache
from math import acosh, pi, sqrt, tanh
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-pair-weak-reference'))
import shifts as weak
sys.path.insert(0, str(HERE.parent/'ew-ww-madloop'))
import ww


@lru_cache(None)
def coefficients(beam):
    """Multipliers of the five Born projections at fixed external kinematics."""
    param = ww.closed.parameters(beam)
    c = weak.constants('F')
    mass = weak.fermions[beam][0]
    m2 = mass**2
    if abs(float(mass)-param['Me']) > 1.e-14:
        raise ValueError('Unexpected lepton mass')
    # External QED self-energy in the same pole convention as MadLoop.
    C = weak.e**2*weak.C
    L = weak.mp.log(weak.z/m2)
    residue = -C*weak.Terms(1, 2, 4+3*L)
    dm = c['dm_'+beam]/mass - C*weak.Terms(3, 0, 4+3*L)
    left, right = [c['d'+hand+'_'+beam] + residue for hand in ('L', 'R')]
    base = 2*c['de'] + weak.linear.counterterms()['dZ_WW']
    sub = [ww.coefficients(param, pole) for pole in (True, False)]
    result = {}
    for energy in sorted({p[0] for p in ww.POINTS}):
        s = weak.mp.mpf(energy)**2
        # GC_68 gives a pure left current in the Z term. Express the
        # two left components through this projection at the same s.
        ratio = weak.sw**2/weak.cw**2
        left_A = 2*ratio*(s-weak.z)/s
        left_Z = 1-ratio
        parts = [base+right,
                 base+right+c['dz']/(s-weak.z),
                 base+dm+(left+right)/2-2*c['ds']+c['dh']/(s-weak.h),
                 base+left-2*c['ds'],
                 2*(c['dc']-c['ds'])+(left-right)*(left_A+left_Z)]
        result[energy] = tuple(
            (float(part.uv)+uv, float(part.ir), float(part.finite)+finite)
            for part, uv, finite in zip(parts, sub[0][energy**2], sub[1][energy**2]))
    return result


def soft(beam, energy, cosine):
    """Expected complex single pole divided by the Born square."""
    m = float(weak.fermions[beam][0])
    w = float(weak.mw)

    def pair(x, timelike=False):
        chi = acosh(x)
        return (chi-1j*pi*timelike)/tanh(chi)

    E = energy/2
    d = cosine*sqrt((E**2-w*w)*(E**2-m*m))
    angular = (pair(2*E**2/(m*m)-1, True)+pair(2*E**2/(w*w)-1, True)-2
               + 2*(pair((E**2-d)/(m*w))-pair((E**2+d)/(m*w))))
    return float(weak.e)**2/(4*pi**2)*angular
