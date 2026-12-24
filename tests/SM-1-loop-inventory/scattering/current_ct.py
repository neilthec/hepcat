"""Local variations for the independent charged-current and exchange MadFKS tests."""
import sys

from inclusive_ct import HERE, line, terms

sys.path.insert(0, str(HERE.parents[1] / 'checks/semileptonic-current-madloop'))
import semileptonic


def reactions():
    for a in 'eml':
        for b in 'eml':
            if a != b:
                yield 'leptonic', ('n'+a, a.upper(), 'n'+b, b.upper())
    for a in 'eml':
        for b, c in zip('uct','dsb'):
            yield 'semileptonic', ('n'+a, a.upper(), b, c.upper())
            yield 'semileptonic', ('N'+a, a, b.upper(), c)
    for a in 'eml':
        yield 'elastic', (a, a.upper(), a, a.upper())
        yield 'exchange', ('n'+a, 'N'+a, a, a.upper())


TASKS = [(kind, legs, order) for kind, legs in reactions()
         for order in (('QCD','QED') if kind=='semileptonic' else ('QED',))]


def negative_currents():
    for kind, (a,b,c,d), order in TASKS:
        if kind=='leptonic':
            yield kind, (a.capitalize(), b.lower(), c.capitalize(), d.lower()), order


def quark_currents():
    for kind, (a,b,c,d), order in TASKS:
        if kind=='semileptonic':
            yield kind, (c,d,a,b), order


def final_neutrinos():
    for a in 'eml':
        for b in 'eml':
            yield 'exchange', (a, a.upper(), 'n'+b, 'N'+b), 'QED'


def routine(kind, legs, order, first=3):
    """Return a fixed-form os_ew_shift(p,mu2,bt,ct) for spin-averaged Born and local interference."""
    initial_quarks=(kind,legs,order) in quark_currents()
    inverse_nu=(kind,legs,order) in final_neutrinos()
    neutral_only=inverse_nu and legs[2]!='n'+legs[0]
    if initial_quarks or inverse_nu:
        # The open currents in the local variation are ordered by species.
        # Interchange both pairs together, which preserves s and t.
        legs = (*legs[2:],*legs[:2])
    if not neutral_only and (kind, legs, order) not in TASKS and (kind, legs, order) not in negative_currents():
        raise ValueError('Unsupported channel or order')
    weak = terms.weak
    qcd = order=='QCD'
    w = weak.w
    a,b,c,d = [terms.external_data(f.lower(),'qcd' if qcd else 'ew','physical') for f in legs]
    de, ds2, dz, dh, dt, dv, pref = terms.constants()
    dg, dw = semileptonic.charged_parameters()
    if qcd:
        dg = dw = dt = terms.ZERO
    # In the exchange topology the neutrino and its charged partner share
    # a W current. Put those same field factors at both ends.
    left = a[3][0] + (c if kind=='exchange' else b)[3][0]
    right = c[3][0] + d[3][0] if kind!='exchange' else left
    vector = right/2 if qcd else (left+right)/2+2*dg
    def chiral(f):
        return f[4]+(f[3][1]-f[3][0])/2
    scalar = vector-dw/w
    if kind=='exchange':
        up = down = scalar+2*chiral(c)
    else:
        common = scalar if qcd else scalar+chiral(b)
        up = common+chiral(c)
        down = common+chiral(d)
    if first not in (3,4):
        raise ValueError('Unexpected outgoing slot')
    decl = [f'      integer, parameter :: first={first}',
            f'      integer, parameter :: colors={3 if kind=="semileptonic" else 1}',
            f'      integer, parameter :: mode={3 if neutral_only else 1 if kind=="elastic" else 2 if kind=="exchange" else 0}']
    for name, value in dict(ma=a[0],mb=b[0],mc=c[0],md=d[0],qa=a[1],qc=c[1],az=tuple(a[2]),
                            cz=tuple(c[2]),mz2=terms.Z,mh2=terms.H,mw2=w,vev=terms.V,
                            gz2=terms.g**2,gw2=(weak.e/weak.sw)**2/2,e2=weak.e**2).items():
        decl.append(line(name+('(2)' if isinstance(value,tuple) else ''), value))
    for name, value in dict(wvec=vector,wup=up,wdn=down,dw=dw,dt=dt,
                            la=a[3][0],ra=a[3][1],lc=c[3][0],rc=c[3][1],
                            common=2*(a[4]-dv)+sum(a[3],terms.ZERO),
                            de=de,ds2=ds2,dz=dz,dh=dh,pref=pref).items():
        decl.append(line(name+'(2)', (value.finite, value.uv+value.ir)))
    source=(HERE/'current_ct.f').read_text().replace('@INPUTS@','\n'.join(decl))
    if neutral_only:
        # No charged exchange for distinct lepton families. Keep the
        # nonexchange Z variation and both external field shifts.
        key='           else\n            wv=-vector'
        if source.count(key)!=1:
            raise ValueError('Unexpected charged-current branch')
        source=source.replace(key,'           elseif(mode.eq.2)then\n            wv=-vector')
    if initial_quarks:
        # Keep the same singlet norm 3 but average over four incident
        # spins and nine colors. The exported IDEN is checked separately.
        if source.count('*colors/4,8)')!=2:
            raise ValueError('Unexpected initial averaging convention')
        source=source.replace('denominator 4 including neutrino beams','denominator 36 for quark beams')
        source=source.replace('*colors/4,8)','*colors/36,8)')
    return source
