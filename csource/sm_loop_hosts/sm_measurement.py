"""Coordinates and input checks shared by two independent integration paths."""
from math import hypot, isfinite, nextafter, sqrt

SAMPLING = {'map_cut', 'angular_map', 'spin_workers', 'seed', 'points', 'iterations', 'samples', 'radiation_samples', 'jet_seed', 'jet_draws', 'run_card'}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def physical(data):
    return {k:v for k,v in data.items() if k not in SAMPLING}


def check_veto_reference(data):
    """The massive veto driver omits the change of quark jet measurement."""
    if data.get('yukawa_scale_GeV'):
        raise ValueError('The veto reference uses on-shell Yukawas')
    if any(data.get(k) for k in ('tagged_jets','dressed_veto','resolved_jets','central_tags','qcd_only')):
        raise ValueError('The veto reference omits the jet measurement. '
                         'For tagged photon fusion use the matched MadFKS workflow.')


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


def transfer_interval(roots, cut, fraction, a, b, c, d):
    """Enclose (p_a - p_c)^2 for a b -> c d (+ massless radiation).

    In the pair frame the daughter momentum and energy increase with Q.
    To boost back, |sinh(y)| <= fraction*roots/(2 Q_min). Bound both
    linear boost terms and the longitudinal change in the spatial dot
    product separately. The unboosted spatial dot is bounded by p*k*cut.
    """
    low = roots*sqrt(1-fraction)
    def energy(s, m, n):
        return (s*s + (m-n)*(m+n))/(2*s)
    def momentum(m, n):
        return sqrt(max(0., (roots-m-n)*(roots+m+n)*
                            (roots-m+n)*(roots+m-n)))/(2*roots)
    beam, daughter = energy(roots,a,b), energy(roots,c,d)
    p, k = momentum(a,b), momentum(c,d)
    sh = fraction*roots/(2*low)
    ch = hypot(1.,sh)
    spread = p*k*cut + sh*(beam*k+p*daughter) + (ch-1)*p*k
    # Pad both limits outwards, including at a two-body threshold.
    pad = 1.e-12*roots*roots
    return (a*a+c*c-2*(beam*ch*daughter+spread)-pad,
            a*a+c*c-2*(beam*energy(low,c,d)-spread)+pad)


def check_transfers(roots, cut, fraction, masses):
    """Require safe transfers for the projected event and its full recoil."""
    require(isfinite(roots) and roots > max(sum(masses[:2]), sum(masses[2:]))
            and 0 < cut < 1 and 0 < fraction < 1-(sum(masses[2:])/roots)**2,
            'Invalid two-body kinematics or radiation cuts')
    for i in (0,1):
        for j in (2,3):
            a,b,c,d = (masses[n] for n in (i,1-i,j,5-j))
            # A causal transfer must come from a decay on one side.
            # Equal nonzero masses allow only zero transfer, excluded
            # for two elastic pairs by the angular cut and energy balance.
            if (a < c and b < d) or (a == c > 0 and b == d > 0):
                continue
            _, high = transfer_interval(roots,cut,fraction,a,b,c,d)
            require(high < 0,
                    f'Cannot exclude a zero-width exchange between legs {i+1} and {j+1} '
                    'throughout the recoil interval. Reduce --cut or --radiation-fraction, '
                    'or choose another --roots.')


def check_jet_transfers(legs, masses, roots, cut, fraction, pt):
    """Prove the Born and photon-recoil sample lies inside the jet transfer cut."""
    for i in (0,1):
        for j in (2,3):
            a,b=legs[i],legs[j]
            if not ((a in ('W+','W-','Z','h') and b.lower() in tuple('udcsbt')) or
                    (b in ('W+','W-','Z','h') and a.lower() in tuple('udcsbt'))):
                continue
            order=[masses[k] for k in (i,1-i,j,5-j)]
            _,upper=transfer_interval(roots,cut,fraction,*order)
            require(upper < -pt*pt, 'The transfer cut could remove a Born or photon event. '
                    'Reduce --tag-pt or tighten the angular cut.')


def check_jet_resolution(cut, soft, collinear, radius):
    # Keep the slicing approximation away from the jet resolution scale.
    # This hierarchy does not replace a cutoff stability study.
    require(soft < sqrt(max(0.,1-cut*cut)) and
            collinear < soft*(1-cut*cut)*radius**2/4,
            'The slicing cutoffs are too large for this jet radius and transverse momentum cut')


def radiation_probes(data):
    cut = data['abs_cos_max']
    hard = min(.023, .60*data['maximum_radiated_fraction'])
    medium = min(1.e-4, .01*hard)
    soft = min(1.e-6, .01*medium)
    if not (0 < soft < medium < hard and 0 < cut < 1):
        raise ValueError('No interior phase space for the requested radiation checks')
    return (-min(.4, cut/2), min(.3, 3*cut/8)), (hard, medium, soft)
