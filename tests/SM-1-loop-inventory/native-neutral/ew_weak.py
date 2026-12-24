"""On-shell EW inputs for W+ W- and W V into fermion pairs."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/'checks/charged-current-boson-madloop'))
import variation as v


def channels():
    for field in v.UP + v.DOWN:
        yield 'W+W-', field
    for sign in ('+', '-'):
        for other in 'AZh':
            for field in v.UP:
                yield 'W'+sign+other, field if sign == '+' else field.capitalize()


def routine(field, beam, line, sector):
    if (beam, field) not in channels():
        raise ValueError('Expected W+W- or W and neutral boson, with matching fermion pair')
    bosons, f, b, sign = v.channel(beam, field)
    other = bosons[1]
    m, q, a, left, dm, _ = v.data(f, sector, 'physical')
    n, r, c, right, dn, _ = v.data(b, sector, 'physical')
    dz, dh, dt, dv, dw, dg, wave, mix, vec, dvec, phi, dphi, de, ds, dgz = v.couplings(sector)
    # Coefficients of the open-line exchanges. The ordering is from
    # the outgoing fermion to its antifermion, also for W- beams.
    if other == 'W':
        allowed = int(f not in v.UP)
        lo = hi = allowed
        m0, _, _, _, di0, _ = v.data(v.PARTNER[f], sector, 'physical')
        m1, di1 = m0, di0
        cb, dcb, dphi_b = 0, v.ZERO, v.ZERO
    else:
        lo, hi, m0, di0, m1, di1 = 0, 1, n, dn, m, dm
        cb, dcb, dphi_b = vec[other], dvec[other], dphi[other]
        if other in ('A', 'Z'):
            partner = 'Z' if other == 'A' else 'A'
            dcb += mix[other]*vec[partner]/cb
            dphi_b += mix[other]*phi[partner]/phi[other]

    def endpoints(mass, charge, z, shift):
        if other == 'W':
            return (v.GW, 0), (dg*v.GW, v.ZERO)
        if other == 'h':
            return (mass/v.V,)*2, ((shift-dv)*mass/v.V,)*2
        if other == 'A':
            return ((v.E*charge,)*2,
                    tuple(de*v.E*charge+mix['A']*v.g*i for i in z))
        return (tuple(v.g*i for i in z),
                tuple(v.g*(dgz*i-charge*ds)+mix['Z']*v.E*charge for i in z))

    cx, dx = endpoints(m, q, a, dm)
    cy, dy = endpoints(n, r, c, dn)
    mass2 = dict(A=0, Z=v.Z, W=v.W, h=v.H)
    decl = [
        f'      integer, parameter :: orientation={sign}',
        f'      integer, parameter :: colors={3 if field.lower() in ("u", "d", "s", "c", "b", "t") else 1}',
        f'      integer, parameter :: nb={len(v.STATES[other])}',
        f'      integer, parameter :: lo={lo},hi={hi}',
    ]
    for name, x in dict(m=m, n=n, mb2=mass2[other], mw2=v.W, mz2=v.Z, mh2=v.H,
                        vev=v.V, gw=v.GW, gz=v.g, charge=q, el=v.E, cb=cb,
                        vh=vec['h'], vz=vec['Z']).items():
        decl.append(line(name, x))
    for name, x in dict(az=a, cx=cx, cy=cy, mi=(m0, m1)).items():
        decl.append(line(name+'(0:1)', tuple(x)))
    # All absorptive transfers are imaginary in this basis and drop out
    # of the real interference. Use the real on-shell shifts throughout.
    for name, x in dict(dx0=dx[0], dx1=dx[1], dy0=dy[0], dy1=dy[1],
                        lx0=left[0], lx1=left[1], ry0=right[0], ry1=right[1],
                        wa=wave['W']+wave[other], di0=di0, di1=di1, dm=dm, dn=dn,
                        de=de, ds=ds, dz=dz, dh=dh, dt=dt, dv=dv, dw=dw, dg=dg,
                        dgz=dgz, dcb=dcb, dphi=dphi_b,
                        dvz=dvec['Z'], dvh=dvec['h']).items():
        decl.append(line(name+'(2)', (x.finite, x.uv+x.ir)))
    return (HERE/'ew-weak.f').read_text().replace('@INPUTS@', '\n'.join(decl))


def pair_routine(beam, line):
    """Local vector-pair terms with the charges in all-incoming order."""
    import boson_pair
    fields = 'WW' if beam == 'W+W-' else beam
    if fields+'WW' not in boson_pair.SLOTS:
        raise ValueError('Expected a neutral pair or W+W- producing W+W-')
    dz, dh, dt, dv, dw, dg, wave, mix, vec, dvec, phi, dphi = boson_pair.parameters()

    def endpoint(q, coupling, shift):
        if q == 'W':
            return v.ZERO
        if q == 'h':
            return shift[q]
        other = 'Z' if q == 'A' else 'A'
        return shift[q]+mix[q]*coupling[other]/coupling[q]

    a, b = fields
    mass2 = dict(A=0, Z=v.Z, W=v.W, h=v.H)
    decl = [
        f'      integer, parameter :: na={len(v.STATES[a])},nb={len(v.STATES[b])}',
        f'      logical, parameter :: fourw=.{str(fields == "WW").lower()}.',
    ]
    for name, x in dict(ma2=mass2[a], mb2=mass2[b], mw2=v.W, mz2=v.Z, mh2=v.H,
                        vev=v.V, g2=(v.E/v.S)**2, va=vec['A'], vz=vec['Z'],
                        vh=vec['h'], ca=vec.get(a, 0), cb=vec.get(b, 0)).items():
        decl.append(line(name, x))
    for name, x in dict(dz=dz, dh=dh, dt=dt, dv=dv, dw=dw, dg=dg,
                        dva=dvec['A'], dvz=dvec['Z'], dvh=dvec['h'],
                        dca=endpoint(a, vec, dvec), dcb=endpoint(b, vec, dvec),
                        dsa=endpoint(a, phi, dphi), dsb=endpoint(b, phi, dphi),
                        wave=wave[a]+wave[b]+2*wave['W'], za=mix['A']).items():
        decl.append(line(name+'(2)', (x.finite, x.uv+x.ir)))
    return (HERE/'ew-pair.f').read_text().replace('@INPUTS@', '\n'.join(decl))
