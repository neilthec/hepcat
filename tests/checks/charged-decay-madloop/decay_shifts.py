"""Conventional on-shell shifts independent of the constructive calculation."""
from functools import lru_cache
from math import acosh, pi, tanh
from pathlib import Path
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'neutral-massive-madloop'))
import neutral
import shifts_neutrino

weak = neutral.on_shell.weak
ct = neutral.on_shell.ww.ct
mp = ct.mp
R = mp.mpf
Terms = weak.Terms
TABLE = weak.model
# Each entry gives mass, partner mass, charge and weak spin.
weak.fermions.update({
    'l': (TABLE['Ml'], 0, -1, -.5),
    'u': (TABLE['Mu'], TABLE['Md'], R(2)/3, .5),
    'd': (TABLE['Md'], TABLE['Mu'], -R(1)/3, -.5),
    'c': (TABLE['Mc'], TABLE['Ms'], R(2)/3, .5),
    's': (TABLE['Ms'], TABLE['Mc'], -R(1)/3, -.5),
})


@lru_cache(None)
def parameters():
    return neutral.physical.inputs()


def real(t):
    return Terms(t.uv, t.ir, mp.re(t.finite))


def as_floats(t, scale):
    pole = t.uv+t.ir
    return float(pole), float(t.finite+mp.log(scale**2)*pole)


def strength(field, sector):
    if sector == 'QCD':
        return R(4)/3*TABLE['GG']**2
    return weak.e**2*weak.fermions[field][2]**2


@lru_cache(None)
def field_shifts(field, sector):
    """Return the three fractional shifts dm/m, ZL and ZR at mu=MZ."""
    m = weak.fermions[field][0]
    if sector == 'EW':
        mass, left, right = map(real, weak.external(field, 'F'))
    else:
        mass = left = right = Terms()
    k = weak.C*strength(field, sector)
    L = mp.log(weak.z/m**2)
    residue = -k*Terms(1,2,4+3*L)
    return mass/m-k*Terms(3,0,4+3*L), left+residue, right+residue


def closed_h(pole):
    p = parameters()
    e, w, z, h, scale = ct.parameters(p)
    de, dw, dz, dh, _ = ct.constants(p, pole)
    sw2 = 1-w/z
    ds = -(w/z)*(dw/w-dz/z)/(2*sw2)

    def sigma(s):
        result = R(0)
        for a, _, q, n in ct.species(p):
            if not q:
                continue
            A = a if pole else a*(1+mp.log(scale/a))
            B = ct.moments(a,a,s,scale,pole)[0]
            result -= n*weak.C*e**2*a/(sw2*w)*(A+(2*a-s/2)*B)
        return result

    if abs(sigma(h)-dh)>R('1e-30'):
        raise ValueError('Inconsistent Higgs mass')
    return de/e-ds-dw/(2*w)-mp.diff(sigma,h)/2


@lru_cache(None)
def scalar_common():
    c = weak.Bosons(weak.mz,weak.mw,weak.mh,4*mp.pi/weak.e**2).counterterms()
    return c['dZ_HH']/2-c['dv_over_v']+Terms(closed_h(True), 0, closed_h(False))


@lru_cache(None)
def scalar(field, sector, scale):
    mass, left, right = field_shifts(field,sector)
    ct = mass+(left+right)/2
    if sector == 'EW':
        ct += scalar_common()
    return as_floats(ct, scale)


def soft_pair(field, sector, parent):
    """Single pole of 2 B*V divided by the Born square for equal masses."""
    m = float(weak.fermions[field][0])
    chi = acosh(parent**2/(2*m*m)-1)
    return 4*float(weak.C*strength(field,sector))*((chi-1j*pi)/tanh(chi)-1)


def closed_z_mix(pole):
    p = parameters()
    e, w, z, h, scale = ct.parameters(p)
    sw2 = 1-w/z
    de, dw, dz, _, _ = ct.constants(p, pole)
    ds = -(w/z)*(dw/w-dz/z)/(2*sw2)
    # Mixed transverse self-energy on the Z shell, divided by z.
    mix = R(0)
    for a, t, charge, n in ct.species(p):
        if charge:
            _, J, K = ct.moments(a, a, z, scale, pole)
            mix += 8*n*weak.C*e**2*charge*(t/2-charge*sw2)*(J-K)
    return -2*sw2*ds-mix


@lru_cache(None)
def vector_common():
    c = weak.Bosons(weak.mz,weak.mw,weak.mh,4*mp.pi/weak.e**2).counterterms()
    base = shifts_neutrino.common(1)
    extra = -2*weak.sw**2*c['ds_over_s']+weak.sw*weak.cw*c['dZ_AZ']/2
    extra += Terms(closed_z_mix(True),0,closed_z_mix(False))
    return base, extra


@lru_cache(None)
def vector(field, sector, scale, helicities, angle):
    """Tree spin weights and the two independent chiral coupling shifts."""
    m, _, charge, t = weak.fermions[field]
    r = m**2/weak.z
    beta = mp.sqrt(1-4*r)
    A, B = t-charge*weak.sw**2, -charge*weak.sw**2
    _, left, right = field_shifts(field,sector)
    base, extra = vector_common() if sector=='EW' else (Terms(),Terms())
    dA = A*(base+left)+charge*extra
    dB = B*(base+right)+charge*extra
    born = (3 if abs(charge)<1 else 1)*weak.z*(weak.e/(weak.sw*weak.cw))**2
    if not helicities:
        norm = (1-r)*(A**2+B**2)+6*r*A*B
        born *= 2*norm/3
        ct = ((1-r)*(A*dA+B*dB)+3*r*(A*dB+B*dA))/norm
    else:
        h, u, v = helicities
        if u == v:
            born *= r*(A+B)**2*((1-angle**2)/2 if h else angle**2)
            ct = (dA+dB)/(A+B)
        else:
            x, y = 1-u*beta, 1+u*beta
            born *= (x*A+y*B)**2/2
            born *= (1+h*u*angle/2)**2/4 if h else (1-angle**2)/2
            ct = (x*dA+y*dB)/(x*A+y*B)
    return float(born), as_floats(ct,scale)


def closed_w(pole):
    p = parameters()
    e, w, z, _, mu2 = ct.parameters(p)
    de, dw, dz, _, _ = ct.constants(p,pole)
    sw2 = 1-w/z
    ds = -(w/z)*(dw/w-dz/z)/(2*sw2)

    def sigma(s):
        result = R(0)
        for i,(up,down) in enumerate(ct.FAMILIES):
            n = 3 if i<3 else 1
            a = R(p[up])**2 if up else R(0)
            b = R(p[down])**2
            B,J,K = ct.moments(a,b,s,mu2,pole)
            result += n*weak.C*e**2/sw2*(2*s*(J-K)-a*B-(b-a)*J)
        return result

    if abs(sigma(w)-dw)>R('1e-30'):
        raise ValueError('Inconsistent W mass')
    return de/e-ds-mp.diff(sigma,w)/2


@lru_cache(None)
def charged_common():
    c = weak.Bosons(weak.mz,weak.mw,weak.mh,4*mp.pi/weak.e**2).counterterms()
    return c['dg_over_g']+c['dZ_WW']/2+Terms(closed_w(True),0,closed_w(False))


@lru_cache(None)
def charged(label, sector, scale):
    key = label[0].lower()
    base = charged_common() if sector == 'EW' else Terms()
    left = field_shifts(key,sector)[1]
    if key in 'eml':
        if sector!='EW':
            raise ValueError('Leptonic QCD decay')
        combined = shifts_neutrino.counterterm(weak.fermions[key][0],1)
        common = shifts_neutrino.common(1)
        partner = Terms(combined[0],0,combined[1])-common
    else:
        partner = field_shifts({'u':'d','c':'s','t':'b'}[key],sector)[1]
    return as_floats(base+(left+partner)/2,scale)


def charged_tree(label,M,m,n):
    strength = float(weak.e/weak.sw)**2
    if label in ('t','T'):
        b,w = (m,n) if label=='t' else (n,m)
        return strength*(M*M+b*b-2*w*w+(M*M-b*b)**2/w**2)/4
    ncol = 1 if label[0] in 'eml' else 3
    return ncol*strength*(2*M*M-m*m-n*n-(m*m-n*n)**2/M**2)/6


def soft_charged(label,sector,M,m,n):
    """All charges outgoing. The timelike phase occurs only between daughters."""
    if sector=='QCD':
        charges = {'t': (-1,1,0), 'T': (1,0,-1)}.get(label,(0,1,-1))
        k = float(weak.C*strength('t','QCD'))
    else:
        if label in ('t','T'):
            charges = (-2/3,-1/3,1) if label=='t' else (2/3,-1,1/3)
        elif label[0] in 'eml':
            charges = (-1,0,1) if label[1]=='+' else (1,-1,0)
        else:
            charges = (-1,2/3,1/3) if label[1]=='+' else (1,-1/3,-2/3)
        k = float(weak.C*weak.e**2)
    masses = M,m,n
    total = sum(q*q for q in charges)
    for i,j in ((0,1),(0,2),(1,2)):
        pair = charges[i]*charges[j]
        if pair:
            x,y,z = masses[i],masses[j],masses[3-i-j]
            chi = acosh(abs(z*z-x*x-y*y)/(2*x*y))
            total += 2*pair*(chi-1j*pi*(i>0))/tanh(chi)
    return -2*k*total
