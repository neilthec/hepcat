"""Coordinates and input checks shared by two independent integration paths."""
from math import isfinite, nextafter

SAMPLING = {'map_cut', 'spin_workers', 'seed', 'points', 'iterations', 'samples', 'radiation_samples', 'jet_seed', 'jet_draws', 'run_card'}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def physical(data):
    return {k:v for k,v in data.items() if k not in SAMPLING}


def same_inputs(a, b, path='inputs'):
    # The model is serialized on different CPUs. Permit at most two
    # adjacent representable numbers, including across a power of two.
    if isinstance(a,dict) and isinstance(b,dict):
        require(a.keys() == b.keys(), f'{path} keys differ {sorted(a.keys() ^ b.keys())}')
        for k in a:
            same_inputs(a[k], b[k], path+'.'+k)
        return
    if isinstance(a,list) and isinstance(b,list):
        require(len(a) == len(b), path+' lengths differ')
        for i,(x,y) in enumerate(zip(a,b)):
            same_inputs(x, y, f'{path}[{i}]')
        return
    if type(a) in (float,int) and type(b) in (float,int):
        ok = isfinite(a) and isfinite(b) and (a==b or
             (type(a)==float or type(b)==float) and nextafter(nextafter(a,b),b)==b)
    else:
        ok = type(a)==type(b) and a==b
    require(ok, f'{path} differs ({a!r} vs {b!r})')


def radiation_probes(data):
    cut = data['abs_cos_max']
    hard = min(.023, .60*data['maximum_radiated_fraction'])
    medium = min(1.e-4, .01*hard)
    soft = min(1.e-6, .01*medium)
    if not (0 < soft < medium < hard and 0 < cut < 1):
        raise ValueError('No interior phase space for the requested radiation checks')
    return (-min(.4, cut/2), min(.3, 3*cut/8)), (hard, medium, soft)
