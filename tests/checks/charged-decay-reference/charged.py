#!/usr/bin/env python3
"""Independent h and Z virtual decays with charged massive model 1 daughters."""
import argparse
import csv
from functools import lru_cache
from itertools import product
from math import acosh, pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "ew-ww-neutral-reference"))
import neutral

b, v, ref, ww = neutral.b, neutral.v, neutral.ref, neutral.ww
ew = ww.ctref
mp = ew.mp
mp.mp.dps = 55
real = mp.mpf
inputs = ew.model
doublets = (("u", "d", "Mu", "Md"), ("c", "s", "Mc", "Ms"), ("t", "b", "Mtp", "Mb"),
            ("ne", "e", None, "Me"), ("nm", "m", None, "Mm"), ("nl", "l", None, "Ml"))
species, partners, colors = {}, {}, {}
for up, down, first, second in doublets:
    for name, mate, key, t in ((up, down, first, .5), (down, up, second, -.5)):
        partners[name] = mate
        colors[name] = 3 if first else 1
        q = real(t)+(real(1)/6 if first else real("-.5"))
        species[name] = (inputs[key] if key else real(0), q, real(t))


def species64(name):
    return tuple(map(float, species[name]))


def two_fermions(tensor, parent, energy, name, external, internal, states, basis, second=None):
    """Use the original two-component links with no internal shell reduction."""
    p, q = (basis @ s for _, s in states)
    m, f = external[0], internal[0]
    right_species, right_internal = (external, internal) if second is None else (second, second)
    M, F = right_species[0], right_internal[0]
    args = ([-p, -q], [m*m, energy**2, M*M], [ww.masses[name], f*f, F*F])
    moments = tensor(*args)
    if name == "A":
        infrared = tensor(*args, ir=1)[1]-moments[1]
        soft = infrared[0, 0, 0]
        infrared[0, 0, 0] = 0.
        np.testing.assert_allclose(infrared, 0., atol=5.e-13)
    source = basis.T.reshape(4, 2, 2)
    slots = {"h": [0], "Z": range(1, 4), "W": range(4)}
    terms = [(ref.vertex(parent, i, f, F, *internal[1:]), source[i], 0)
             for i in slots[parent]]

    def links(state, ext, partner):
        k = np.vstack([np.zeros(4), energy*basis])
        line = np.array([[v.raw_ends(point, name, i, ext, partner, state)
                          for point in k] for i in range(4)])
        line[:, 1:] = (line[:, 1:]-line[:, :1])/energy
        return np.einsum("ij,jabcd->iabcd", basis, line)

    left = links(states[0], external, internal)
    right = links(states[1], right_species, right_internal)
    raw = v.contracted(left, right, terms)[0].reshape(4, 5, 4, 5, 2, 2, 4)
    result = np.zeros((2, 3, 4, 2, 2), complex)
    for direction in (2, 3):
        slots = [0, 1, 2, direction+1]
        block = raw[:, slots][:, :, :, slots]
        for full in (False, True):
            spin = ww.projector(ww.polynomial(direction), name, full)
            if name == "h":
                spin *= -1
            poly = np.einsum("iajbuvh,cdij->abcdhuv", block, spin)
            result[int(full), :2] += ww.average(moments, poly, 4, direction, full)
            if name == "A":
                result[int(full), 2] += soft*poly[0, 0, 0, 0]/2
    # The angular continuation is in average(). The additional direct
    # metric contraction outside the spinor chain gives the local term.
    if name != "h":
        result[1, 1] -= result[0, 0]*np.array([1. if parent == "W" else .5, 1., 1., 1.])[:, None, None]
    return ww.C*result[1]


def two_bosons(tensor, parent, energy, external, partner, states, basis, reroute):
    p, q = (basis @ s for _, s in states)
    source = np.zeros((3, 4, 4))
    if parent == "h":
        source[2, 0, 0] = 1.
        paths = [("Z", "Z"), ("W", "W"), ("h", "h")]
    else:
        source[1, 1:, 1:] = np.eye(3)
        paths = [("Z", "h"), ("h", "Z"), ("W", "W")]
    result = np.zeros((3, 4, 2, 2), complex)
    for X, Y in paths:
        f = partner[0] if X == "W" else external[0]
        m = external[0]
        loop = b.open_line(X, Y, external, f, states, basis)
        a, d = ww.masses[X], ww.masses[Y]
        if reroute:
            offset = p
            moments = tensor([p-q, p], [energy**2, m*m, m*m], [a, d, f*f])
        else:
            offset = np.zeros(4)
            moments = tensor([-p, -q], [m*m, energy**2, m*m], [f*f, a, d])
        value = b.evaluate(X, Y, loop, source.reshape(3, 4, 2, 2), p, q, external[2],
                           moments, True, offset)
        result[:2] += value.reshape(2, 2, 2, 4).transpose(0, 3, 1, 2)
    return ww.C*result


def currents(parent, external, states, basis):
    """Born current and the two separate chiral products without couplings."""
    row, col = (pair for pair, _ in states)
    left = np.zeros((4, 2, 2), complex)
    right = np.zeros_like(left)
    m, charge, t = external
    if parent == "h":
        left[0] = row[1].T.conj() @ col[0]
        right[0] = row[0].T.conj() @ col[1]
        return (left+right)*m/ww.vev, left, right
    for i in range(1, 4):
        P = ww.matrix(basis[i])
        left[i] = row[0].T.conj() @ P @ col[0]
        right[i] = -row[1].T.conj() @ P @ col[1]
    tree = (t*left-charge*ww.sw**2*(left+right))*ww.g/ww.cw
    return tree, left, right


def vertex(tensor, parent, field, reroute=False):
    energy = v.mass[parent]
    external, partner = map(species64, (field, partners[field]))
    states = v.line(1, external, energy, 1.)
    basis = b.axes(1., reroute)
    born, left, right = currents(parent, external, states, basis)
    weak = two_bosons(tensor, parent, energy, external, partner, states, basis, reroute)
    for particle in ("Z", "W", "h"):
        internal = partner if particle == "W" else external
        weak += two_fermions(tensor, parent, energy, particle, external, internal, states, basis)
    photo = two_fermions(tensor, parent, energy, "A", external, external, states, basis)
    # Eikonal phase, including the sign of the time-like continuation.
    m, q, _ = external
    r = energy**2/(2*m*m)-1
    target = 2*ww.C*ww.e**2*q*q*(acosh(r)-1j*pi)/sqrt(1-1/r**2)
    np.testing.assert_allclose(photo[2], target*born, atol=3.e-13, rtol=1.e-11)
    return born, left, right, weak, photo


@lru_cache(None)
def closed(scale, pole):
    """Closed-doublet shifts from real pole masses and external residues."""
    w, z, h, sw, cw = ew.w, ew.z, ew.h, ew.sw, ew.cw
    mu2 = z*scale**2
    K = ew.C*ew.e**2
    de = dw = dz = zz = az = hh = wave = 0
    for up, down, _, _ in doublets:
        a, d = species[up][0]**2, species[down][0]**2
        if pole:
            charged, slope = w/3-(a+d)/2, real(1)/3
        else:
            # Real part of the W two-point function. Split the parameter
            # integral at both roots of the scalar logarithm.
            radius = mp.sqrt((w-a-d)**2-4*a*d)/(2*w)
            center = (w+a-d)/(2*w)
            r, t = center-radius, center+radius
            cuts = [0, 1]+[v for v in (r, t) if not v.imag and 0 < v < 1]

            def density(x):
                m = (1-x)*a+x*d
                u = x*(1-x)
                return (2*w*u-m+2j*u)*mp.log(mu2/abs(m-w*u)) if m != w*u else 0

            value = mp.quad(density, sorted(cuts))
            charged = value.real

            def partial(x, y):
                return (x*(1-x))**2/(x-y)*mp.log(abs((1-x)/x)) if x else 0

            # Dispersive slope. The light doublets need a principal value.
            # At model 1 masses the top-bottom pair has two real roots.
            if r.imag or t.imag:
                raise ValueError("Check the complex roots of the W parameter integral")
            slope = value.imag + real(1)/6+(r+t-2)/2+(r+t-1)**2-r*t+partial(r,t)+partial(t,r)
        n = colors[up]
        dw += n*K/sw**2*charged
        wave -= n*K/sw**2*slope
        for flavor in (up, down):
            mass, charge, isospin = species[flavor]
            m = mass**2
            vector = (isospin/2-charge*sw**2)/(sw*cw)
            axial = isospin/(2*sw*cw)
            log0 = 1 if pole else mp.log(mu2/m) if m else 0
            de += 2*n*K*charge**2*log0/3

            def B(s):
                if pole:
                    return 1
                if not m:
                    return 2+mp.log(mu2/s)
                beta = mp.sqrt(1-4*m/s)
                if beta.imag:
                    return 2+log0-2*beta.imag*mp.atan(1/beta.imag)
                return 2+log0-2*beta*mp.atanh(beta)

            def current(s):
                return 4*n*K*((s+2*m)*B(s)-2*m*log0-(0 if pole else s/3))/3

            def sigma(s):
                return (vector**2+axial**2)*current(s)-8*n*K*axial**2*m*B(s)

            dz += sigma(z)
            zz -= mp.diff(sigma, z)
            az -= 2*charge*vector*current(z)/z
            hh += 2*n*ew.C*m/ew.vev**2*mp.diff(lambda s: (4*m-s)*B(s), h)

    dc = (dw/w-dz/z)/2
    ds = -(cw/sw)**2*dc
    return dict(de_over_e=de, ds_over_s=ds, dc_over_c=dc, dv_over_v=dw/(2*w)+ds-de,
                dZ_ZZ=zz, dZ_HH=hh, dZ_AZ=az, dZ_WW=wave)


@lru_cache(None)
def common(scale):
    u = ew.Unitary(ew.mz, ew.mw, ew.mh, 4*mp.pi/ew.e**2, scale*ew.mz)
    t = u.counterterms()
    uv, finite = closed(scale, True), closed(scale, False)
    for key in uv:
        t[key] += ew.Terms(uv[key], 0, finite[key])
    return u, t


@lru_cache(None)
def external(field, scale):
    """Fractional weak mass shift and the two chiral external shifts."""
    m, charge, t = species[field]
    n = species[partners[field]][0]
    if not m:
        raise ValueError("Expected a massive external charge")
    u, _ = common(scale)
    s = m*m
    L = R = S = d = ew.Terms()
    for name, f, left, right in (
            ("W", n, ew.e/(mp.sqrt(2)*ew.sw), 0),
            ("Z", m, ew.e*(t-charge*ew.sw**2)/(ew.sw*ew.cw), -ew.e*charge*ew.sw/ew.cw),
            ("h", m, m/ew.vev, m/ew.vev)):
        a, b2 = f*f, ww_mass(name)
        bubble = u.bubble(s, a, b2)
        B, Bp = bubble.value, bubble.slope
        Q = ((s+a-b2)*B+u.A(b2)-u.A(a))/(2*s)
        Qp = (B+(s+a-b2)*Bp-2*Q)/(2*s)
        if name == "h":
            v0, v1, s0, s1 = -Q, -Qp, -B, -Bp
        else:
            longitudinal = B+u.A(a)/b2
            v0 = 2*Q-ew.dim(Q)+longitudinal-(s-a)*(B-Q)/b2
            v1 = 2*Qp-ew.dim(Qp)+Bp-(B-Q+(s-a)*(Bp-Qp))/b2
            s0, s1 = ew.dim(B)-longitudinal, ew.dim(Bp)-Bp
        L += left**2*v0
        R += right**2*v0
        S += left*right*f*s0
        d += s*(left**2+right**2)*v1+2*m*left*right*f*s1
    return tuple(ew.Terms(v.uv, v.ir, mp.re(v.finite))
                 for v in (-ew.C*((L+R)/2+S/m), ew.C*(L+d), ew.C*(R+d)))


def ww_mass(name):
    return {"W": ew.w, "Z": ew.z, "h": ew.h}[name]


def ct_array(x):
    return np.array([float(x.uv), float(x.finite), float(x.ir)])


def massless_shifts(m, coupling2, scale):
    # Feynman-gauge photon or gluon contribution to the two poles
    # and the external fermion residue. Real on-shell subtraction.
    u, _ = common(scale)
    s = m*m
    pole = u.bubble(s, s, 0)
    Q = pole.value-u.A(s)/(2*s)
    Qp = (pole.value-2*Q)/(2*s)+pole.slope
    k = ew.C*coupling2
    v = 2*Q-ew.dim(Q)
    dv = 2*Qp-ew.dim(Qp)+ew.dim(pole.slope)
    return -k*(v+ew.dim(pole.value)), k*(v+2*s*dv)


def counterterm(parent, field, scale, left, right, qcd):
    _, t = common(scale)
    m, charge, isospin = species[field]
    strength = inputs["GG"]**2*4/3 if qcd else (charge*ew.e)**2
    dm, dL = massless_shifts(m, strength, scale)
    dR = dL
    var = lambda key: ew.Terms() if qcd else t[key]
    if not qcd:
        delta, l, r = external(field, scale)
        dm, dL, dR = dm+delta, dL+l, dR+r
    if parent == "h":
        a = b = m/ew.vev*(dm-var("dv_over_v")+(var("dZ_HH")+dL+dR)/2)
    else:
        factor = ew.e/(ew.sw*ew.cw)
        universal = var("de_over_e")-var("ds_over_s")-var("dc_over_c")+var("dZ_ZZ")/2
        common_z = -2*charge*ew.sw**2*factor*var("ds_over_s")+ew.e*charge*var("dZ_AZ")/2
        a = factor*(isospin-charge*ew.sw**2)*(universal+dL)+common_z
        b = -factor*charge*ew.sw**2*(universal+dR)+common_z
    return ct_array(a)[:,None,None,None]*left+ct_array(b)[:,None,None,None]*right


def project(tree, loop, i, j):
    """Rephase the one allowed parent spin with its Born amplitude."""
    B = tree[:, i, j]
    X = loop[:, :, i, j]
    norm = np.linalg.norm(B)
    if not norm:
        np.testing.assert_allclose(X, 0, atol=1.e-13)
        return None
    unit = B/norm
    projected = X @ unit.conj()
    np.testing.assert_allclose(X, np.outer(projected, unit), rtol=1.e-12, atol=1.e-13)
    return projected


def generate(library, output):
    tensor = ww.tensors(library)
    lib = ww.ct.CDLL(str(library.resolve()))
    lib.start.argtypes = [ww.ct.c_double]
    lib.start.restype = ww.ct.c_int
    rows, checks, previous = [], [], {}
    for scale in (1, 2):
        if scale != 1 and lib.start(ww.z*scale**2) != 113:
            raise ValueError("Use 113-bit COLLIER")
        for parent, field in product(("h", "Z"), ("e", "m", "l", "u", "d", "s", "c", "b")):
            data = vertex(tensor, parent, field)
            tree, left, right, weak, photo = data
            if scale == 1:
                other = vertex(tensor, parent, field, True)
                unrotate = b.axes(1., False) @ b.axes(1., True).T
                for a, rotated in zip(data, other):
                    aligned = np.einsum("ij,...jab->...iab", unrotate, rotated)
                    checks.append(np.max(abs(a-aligned))/np.linalg.norm(tree))
            m, charge, _ = species[field]
            for qcd in ((False, True) if colors[field] == 3 else (False,)):
                bare = (photo*float(4*inputs["GG"]**2/(3*(ew.e*charge)**2)) if qcd
                        else weak+photo)
                shifts = counterterm(parent, field, scale, left, right, qcd)
                weight = colors[field]/(1 if parent == "h" else 3)
                for i, j in product(range(2), repeat=2):
                    proper = project(tree, bare, i, j)
                    ct = project(tree, shifts, i, j)
                    if parent == "h" and i != j:
                        if proper is not None or ct is not None:
                            raise ValueError("Unexpected scalar helicity")
                        continue
                    born = np.linalg.norm(tree[:, i, j])
                    total = proper+ct
                    checks.extend([abs(total[0])/born, abs(proper[0].imag)/born,
                                   np.max(abs(ct.imag))/born])
                    key = parent, field, qcd, i, j
                    if scale == 1:
                        previous[key] = total
                    else:
                        last = previous[key]
                        checks.extend([abs(last[2]-total[2])/born,
                                       abs(total[1]-last[1]-np.log(4)*last[2])/born])
                    rows.append([parent, field, float(m), scale*sqrt(ww.z), 2*i-1, 2*j-1,
                                 "qcd" if qcd else "ew", weight, born,
                                 proper[0].real, proper[2].real, proper[2].imag,
                                 proper[1].real, proper[1].imag,
                                 ct[0].real, ct[2].real, ct[1].real,
                                 total[0].real, total[2].real, total[2].imag,
                                 total[1].real, total[1].imag])
    print(len(rows), "signed amplitudes, maximum normalized check", max(checks))
    if len(rows) != 156 or max(checks) > 2.e-10 or not np.isfinite(checks).all():
        raise ValueError("Check rotation, scale or UV cancellation")
    with output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("parent field mass mu h1 h2 group weight born vertex_uv "
                         "vertex_ir_re vertex_ir_im vertex_re vertex_im ct_uv ct_ir ct_re "
                         "uv ir_re ir_im re im").split())
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("output", type=Path)
    options = parser.parse_args()
    generate(options.library, options.output)
