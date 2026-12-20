"""Independent real on-shell subtractions for the fermion-loop MadLoop probe."""
from functools import lru_cache
import mpmath as mp

mp.mp.dps = 45
R = mp.mpf
half = R(1)/2
third = R(1)/3
FAMILIES = [('MU', 'MD'), ('MC', 'MS'), ('MT', 'MB'), (None, 'Me'), (None, 'MM'), (None, 'MTA')]


def species(p):
    for i, (upper, lower) in enumerate(FAMILIES):
        nc = 3 if i<3 else 1
        yield R(p[upper])**2 if upper else R(0), half, 2*third if i<3 else 0, nc
        yield R(p[lower])**2, -half, -third if i<3 else -1, nc


def parameters(p):
    return (mp.sqrt(4*mp.pi/p['aEWM1']), R(p['MW'])**2, R(p['MZ'])**2,
            R(p['MH'])**2, R(p['MU_R'])**2)


@lru_cache(None)
def moments(a, b, s, mu2, pole):
    """Return the first three real moments of Delta - log(D(x)/mu^2)."""
    if pole:
        return [R(1), half, third]
    def primitive(z, j):
        def term(y, k):
            return y**(k+1)*(mp.log(y)-R(1)/(k+1))/(k+1) if y else R(0)
        return sum(mp.binomial(j, k)*z**(j-k)*(term(1-z, k)-term(-z, k))
                   for k in range(j+1))
    mid = (s+a-b)/(2*s)
    diff = mp.sqrt(mid**2-a/s)
    return [mp.log(mu2/s)/(j+1)-mp.re(primitive(mid+diff, j)+primitive(mid-diff, j))
            for j in range(3)]


def constants(p, pole):
    """d e, d M_W^2, d M_Z^2, d M_h^2 and the tadpole mass insertion."""
    e, w, z, h, scale = parameters(p)
    cw2 = w/z
    sw2 = 1-cw2
    C = R(1)/(16*mp.pi**2)
    de = dw = dz = dh = tad = R(0)
    for a, t, q, n in species(p):
        a0 = a if pole else (a*(1+mp.log(scale/a)) if a else R(0))
        if q:
            de += n*C*e**3*q*q*2*third*(1 if pole else mp.log(scale/a))
            y2 = e**2*a/(4*sw2*w)
            B = moments(a, a, h, scale, pole)[0]
            dh -= 4*n*C*y2*(a0+(2*a-h/2)*B)
            tad -= 4*n*C*y2*a0
        v2 = e**2/(sw2*cw2)*(t/2-q*sw2)**2
        a2 = e**2/(sw2*cw2)*(t/2)**2
        B, J, K = moments(a, a, z, scale, pole)
        dz += 8*n*C*((v2+a2)*z*(J-K)-a2*a*B)
    for i, (up, down) in enumerate(FAMILIES):
        n = 3 if i<3 else 1
        a = R(p[up])**2 if up else R(0)
        b = R(p[down])**2
        B, J, K = moments(a, b, w, scale, pole)
        dw += n*C*e**2/sw2*(2*w*(J-K)-a*B-(b-a)*J)
    return de, dw, dz, dh, tad


def square(p, energy, u, neutral, inputs, bubbles=None, t=0):
    """Spin and color summed tree with 1/4 initial average at varied inputs."""
    e, w, z, h, tad = inputs
    s = R(energy)**2
    u = R(u)
    mi, mf = R(p['Me']), R(p['MT'])
    bi2, bf2 = 1-4*mi**2/s, 1-4*mf**2/s
    xu = mp.sqrt(bi2*bf2)*u
    vv = -e**2*2*third/s
    va=av=aa=ss=pp=R(0)
    if neutral:
        sw2 = 1-w/z
        Z = e**2/(sw2*(1-sw2)*(s-z))
        vi, ai = sw2-half/2, half/2
        vf, af = half/2-2*third*sw2, -half/2
        vv += Z*vi*vf
        va, av, aa = Z*vi*af, Z*ai*vf, Z*ai*af
        y = e**2*mi*mf/(4*sw2*w)
        ss, pp = -y/(s-h), -y/(s-z-tad)
    longitudinal = s*pp-4*mi*mf*aa
    if bubbles:
        # Once the Goldstone tadpole has been included the longitudinal
        # response may be evaluated directly with the unitary projection.
        vv1, va1, av1, aa1, ss1, L1 = bubbles
        vv += t*vv1
        va += t*va1
        av += t*av1
        aa += t*aa1
        ss += t*ss1
        longitudinal += t*L1
    return 3*(s**2*(vv**2*(3-bi2-bf2+xu**2) + va**2*(2*bf2-bi2*bf2+xu**2)
                + av**2*(2*bi2-bi2*bf2+xu**2) + aa**2*(bi2*bf2+xu**2)
                + ss**2*bi2*bf2 + 4*xu*(vv*aa+va*av))
             + longitudinal**2 - 8*mi*mf*s*xu*ss*vv)


def tree_and_ct(p, E, u, neutral, ct):
    tree = (*parameters(p)[:4], R(0))
    def derivative(direction):
        def changed(t):
            return square(p, E, u, neutral, [x+t*d for x, d in zip(tree, direction)])
        return mp.diff(changed, R(0))
    return [float(square(p, E, u, neutral, tree)), *(float(derivative(d)) for d in ct)]


def photon_control(p, E):
    """Closed form for the subtracted photon bubble interference / Born."""
    total = R(0)
    for a, t, q, n in species(p):
        if not q:
            continue
        r = a/R(E)**2
        v = mp.sqrt(1-4*r)
        total += n*q**2*(-5*third-4*r+(1+2*r)*v*mp.log((1+v)/(1-v)))
    return float(2*third*total/(mp.pi*p['aEWM1']))

def neutral_bubbles(p, E):
    """Independent finite direct check, combining longitudinal terms first."""
    e, w, z, h, scale = parameters(p)
    s = R(E)**2
    sw2 = 1-w/z
    g = e/mp.sqrt(sw2*(1-sw2))
    C = R(1)/(16*mp.pi**2)
    P_AA = P_AZ = P_ZZ = P_H = P_L = R(0)
    for a, t, q, n in species(p):
        B, J, K = moments(a, a, s, scale, False)
        v = g*(t/2-q*sw2)
        af = -g*t/2
        X = 8*n*C*s*(J-K)
        P_AA += X*(e*q)**2
        P_AZ += X*(e*q)*v
        P_ZZ += X*(v**2+af**2)-8*n*C*af**2*a*B
        P_L -= 8*n*C*af**2*a*B
        if a:
            P_H -= 4*n*C*e**2*a/(4*sw2*w)*(a*(1+mp.log(scale/a))+(2*a-s/2)*B)

    vi, ai = g*(sw2-half/2), g*half/2
    vf, af = g*(half/2-2*third*sw2), -g*half/2
    def vector(ia, iz, fa, fz):
        return -(P_AA*ia*fa/s**2 + P_AZ*(ia*fz+iz*fa)/(s*(s-z)) + P_ZZ*iz*fz/(s-z)**2)
    mi, mf = R(p['Me']), R(p['MT'])
    y = e**2*mi*mf/(4*sw2*w)
    return (vector(-e, vi, 2*third*e, vf), vector(-e, vi, 0, af),
            vector(0, ai, 2*third*e, vf), vector(0, ai, 0, af),
            y*P_H/(s-h)**2, -y*P_L/z)


def neutral_control(p, E, u, constants, bubbles):
    tree = (*parameters(p)[:4], R(0))
    direction = (*constants[:4], R(0))
    def changed(t):
        inputs = [x+t*d for x, d in zip(tree, direction)]
        return square(p, E, u, True, inputs, bubbles, t)
    return float(mp.diff(changed, R(0)))
