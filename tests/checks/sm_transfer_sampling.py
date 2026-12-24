"""Angular importance sampling for the independent elastic-transfer reference."""
import math

NAME='inverse-transfer'


def pole(data):
    if data['provider']!='neutral_transfer' or data['legs'][:2]!=data['legs'][2:]:
        raise ValueError('Expected an elastic current in the physical order')
    a,b=data['masses'][:2]
    q=data['energy_GeV']
    if not (q>a+b and 0<data['abs_cos_max']<1):
        raise ValueError('Expected an open channel and an interior angle cut')
    # The two equal incoming and outgoing momentum magnitudes give
    # t=-2 k²(1-z). The photon couples only for two charged currents.
    k2=(q-a-b)*(q+a+b)*(q-b+a)*(q+b-a)/(4*q*q)
    mass=0. if a>0 else data['model']['mz']
    return 1+mass*mass/(2*k2)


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
    return c*(2*d*x-(d-c))/(d-c+2*c*x)


def measure(data,z):
    """Return the stratum coordinate and dz/(2 cut dx) at this point."""
    d,c=pole(data),data['abs_cos_max']
    if not (math.isfinite(z) and -c<z<c):
        raise ValueError('Angle outside transfer cut')
    if data['legs'][0]==data['legs'][1]:
        return (1+z*(d-c)/(c*(d-abs(z))))/2,(d-abs(z))**2/(d*(d-c))
    return (z+c)*(d-c)/(2*c*(d-z)),(d-z)**2/((d-c)*(d+c))
