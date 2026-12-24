"""Angular importance sampling for the independent elastic-transfer reference."""
import math

NAME='inverse-transfer'


def pole(data):
    a,b,c,d=data['masses']
    q=data['energy_GeV']
    if not (q>max(a+b,c+d) and 0<data['abs_cos_max']<1):
        raise ValueError('Expected an open channel and an interior angle cut')
    def square(a,b):
        return (q-a-b)*(q+a+b)*(q-b+a)*(q+b-a)/(4*q*q)
    if data['provider']=='weak_transfer':
        # t = a²+c²-2Ei*Ef+2ki*kf*z, with unequal masses at both ends.
        Ei=(q*q+a*a-b*b)/(2*q)
        Ef=(q*q+c*c-d*d)/(2*q)
        z=(data['model']['mw']**2-a*a-c*c+2*Ei*Ef)/(2*math.sqrt(square(a,b)*square(c,d)))
        if z<=data['abs_cos_max']:
            raise ValueError('The angular interval reaches an on-shell W')
        return z
    if data['provider']=='boson_transfer':
        # u-m_f² = -2 ki kf (pole+cos theta). The charged fermion
        # changes its energy when the boson changes species.
        Ei=(q*q+a*a-b*b)/(2*q)
        Ef=(q*q+d*d-c*c)/(2*q)
        z=(2*Ei*Ef-a*a)/(2*math.sqrt(square(a,b)*square(c,d)))
        if b!=d or z<=data['abs_cos_max']:
            raise ValueError('Expected a spacelike Compton interval')
        return z
    if (data['provider'] not in ('neutral_transfer','quark_pair') or data['legs'][:2]!=data['legs'][2:]
            or (a,b)!=(c,d)):
        raise ValueError('Expected an elastic current in the physical order')
    mass=0. if a>0 else data['model']['mz']
    return 1+mass*mass/(2*square(a,b))


def cosine(data,x):
    """Draw uniformly in 1/(M²-t) over the requested angular region."""
    d,c=pole(data),data['abs_cos_max']
    if not 0<=x<=1:
        raise ValueError('Sampling variable outside the unit interval')
    if data['legs'][0]==data['legs'][1]:
        # Equal fermions have both the t and u photon exchanges.
        # Use a continuous map of the two half intervals.
        u=2*x-1
        return d*c*u/(d-c+c*abs(u))
    if data['provider']=='boson_transfer':
        return c*(2*d*x-(d+c))/(d+c-2*c*x)
    return c*(2*d*x-(d-c))/(d-c+2*c*x)


def measure(data,z):
    """Return the stratum coordinate and dz/(2 cut dx) at this point."""
    d,c=pole(data),data['abs_cos_max']
    if not (math.isfinite(z) and -c<z<c):
        raise ValueError('Angle outside transfer cut')
    if data['legs'][0]==data['legs'][1]:
        return (1+z*(d-c)/(c*(d-abs(z))))/2,(d-abs(z))**2/(d*(d-c))
    if data['provider']=='boson_transfer':
        return (z+c)*(d+c)/(2*c*(d+z)),(d+z)**2/((d-c)*(d+c))
    return (z+c)*(d-c)/(2*c*(d-z)),(d-z)**2/((d-c)*(d+c))
