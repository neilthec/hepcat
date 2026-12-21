#!/usr/bin/env python3
"""Independent unitary-gauge check of Z decays to the three neutrino pairs."""
import argparse
import csv
from functools import lru_cache
from math import sqrt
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
species = (0., 0., .5)
mz = sqrt(ww.z)


def two_fermions(tensor, name, internal, states, basis):
    """Unreduced rank-four numerator, including both longitudinal momenta."""
    p, q = (basis @ s for _, s in states)
    f = internal[0]
    integrals = tensor([-p, -q], [0., ww.z, 0.], [ww.masses[name], f*f, f*f])
    source = basis.transpose().reshape(4, 2, 2)
    terms = [(ref.vertex("Z", i, f, *internal), source[i], 0) for i in range(4)]

    def links(state):
        k = np.vstack([np.zeros(4), mz*basis])
        line = np.array([[v.raw_ends(point, name, i, species, internal, state)
                          for point in k] for i in range(4)])
        line[:, 1:] = (line[:, 1:] - line[:, :1])/mz
        return np.einsum("ij,jabcd->iabcd", basis, line)

    left, right = map(links, states)
    contraction = v.contracted(left, right, terms)[0].reshape(4, 5, 4, 5, 2, 2, 4)
    result = np.zeros((2, 2, 4, 2, 2), complex)
    for direction in (2, 3):
        slots = [0, 1, 2, direction+1]
        block = contraction[:, slots][:, :, :, slots]
        for full in (False, True):
            spin = ww.projector(ww.polynomial(direction), name, full)
            poly = np.einsum("iajbuvh,cdij->abcdhuv", block, spin)
            result[int(full)] += ww.average(integrals, poly, 4, direction, full)
    # Continue the metric contraction around the spinor product. The
    # angular contribution was included in average(). Only the three
    # spatial polarizations of a resting massive Z are needed.
    result[1, 1, 1:] -= result[0, 0, 1:]
    return result[1, :, 1:]


def two_bosons(tensor, mass, states, basis, reroute):
    """Two W projectors, one lepton link and the WWZ coupling."""
    p, q = (basis @ s for _, s in states)
    source = np.zeros((3, 4, 4))
    source[1] = np.eye(4)
    loop = b.open_line("W", "W", species, mass, states, basis)
    if reroute:
        offset = p
        integrals = tensor([p-q, p], [ww.z, 0., 0.], [ww.w, ww.w, mass*mass])
    else:
        offset = np.zeros(4)
        integrals = tensor([-p, -q], [0., ww.z, 0.], [mass*mass, ww.w, ww.w])
    value = b.evaluate("W", "W", loop, source.reshape(3, 4, 2, 2), p, q, species[2],
                       integrals, True, offset)
    return value.reshape(2, 2, 2, 4).transpose(0, 3, 1, 2)[:, 1:]


def vertex(tensor, mass, angle, reroute):
    """Extract the complex multiple of the two-component Born current."""
    states = v.line(1, species, mz, angle)
    basis = b.axes(angle, reroute)
    row, col = (pair for pair, _ in states)
    born = np.array([ref.paired(row, v.act("Z", i, species, col)) for i in range(4)])
    born = np.einsum("ij,jab->iab", basis, born)[1:]
    norm = np.vdot(born, born).real
    np.testing.assert_allclose(norm, 2*ww.nu**2*ww.z, rtol=1.e-14)
    terms = np.array([two_fermions(tensor, "Z", species, states, basis),
                      two_fermions(tensor, "W", (mass, -1., -.5), states, basis),
                      two_bosons(tensor, mass, states, basis, reroute)])*ww.C
    result = np.einsum("ijk,pqijk->pq", born.conj(), terms)/norm
    np.testing.assert_allclose(result[..., None, None, None]*born, terms, atol=1.e-13)
    np.testing.assert_allclose(result[:, 0].imag, 0, atol=1.e-15)
    return result.sum(axis=0)



def closed(scale):
    """On-shell variations of e, s_W, c_W and the external Z from closed doublets."""
    w, z, sw, cw = ew.w, ew.z, ew.sw, ew.cw
    mu2 = z*scale**2
    e2 = ew.e**2
    K = ew.C*e2
    shifts = []
    for pole in (True, False):
        de = dw = dz = derivative = 0
        for up, down, colors in (("Mu", "Md", 3), ("Mc", "Ms", 3), ("Mtp", "Mb", 3),
                                 ("", "Me", 1), ("", "Mm", 1), ("", "Ml", 1)):
            a = ew.model[up]**2 if up else 0
            d = ew.model[down]**2
            if pole:
                charged = w/3-(a+d)/2
            else:
                # Split the real logarithm at each threshold.
                radius = mp.sqrt((w-a-d)**2-4*a*d)/(2*w)
                center = (w+a-d)/(2*w)
                cuts = [0, 1]+[r for r in (center-radius, center+radius)
                                if not r.imag and 0 < r < 1]

                def density(x):
                    m = (1-x)*a+x*d
                    t = w*x*(1-x)
                    return (2*t-m)*mp.log(mu2/abs(m-t)) if m != t else 0

                charged = mp.quad(density, sorted(cuts))
            dw += colors*K/sw**2*charged

            for m, t in [(a, mp.mpf(".5")), (d, mp.mpf("-.5"))]:
                charge = t+(mp.mpf(1)/6 if colors == 3 else -mp.mpf(".5"))
                vector = (t/2-charge*sw**2)/(sw*cw)
                axial = t/(2*sw*cw)
                log0 = 1 if pole else mp.log(mu2/m) if m else 0
                de += 2*colors*K*charge**2*log0/3

                def sigma(s):
                    if pole:
                        B = 1
                    elif not m:
                        B = 2+mp.log(mu2/s)
                    else:
                        beta = mp.sqrt(1-4*m/s)
                        if beta.imag:
                            B = 2+log0-2*beta.imag*mp.atan(1/beta.imag)
                        else:
                            B = 2+log0-2*beta*mp.atanh(beta)
                    v = ((s+2*m)*B-2*m*log0-(0 if pole else s/3))/6
                    return 8*colors*K*((vector**2+axial**2)*v-axial**2*m*B)

                dz += sigma(z)
                derivative += mp.diff(sigma, z)

        dc = (dw/w-dz/z)/2
        ds = -(cw/sw)**2*dc
        shifts.append(de-dc-ds-derivative/2)
    return ew.Terms(shifts[0], 0, shifts[1])


@lru_cache(None)
def common(scale):
    u = ew.Unitary(ew.mz, ew.mw, ew.mh, 4*mp.pi/ew.e**2, scale*ew.mz)
    t = u.counterterms()
    boson = t["de_over_e"]-t["ds_over_s"]-t["dc_over_c"]+t["dZ_ZZ"]/2
    return u, boson+closed(scale)


def counterterm(scale, mass):
    """Unitary-gauge external fields and the variation of e/(2 s_W c_W)."""
    u, shifts = common(scale)
    for a, b2, g2 in [(mass**2, ew.w, ew.e**2/(2*ew.sw**2)),
                      (0, ew.z, ew.e**2/(4*ew.sw**2*ew.cw**2))]:
        B = u.bubble(0, a, b2).value
        # The vector moment on the massless external shell is finite.
        # Project before taking p^2 to zero to avoid a vanishing Gram determinant.
        Q = ew.Terms(mp.mpf(".5"), 0,
                     mp.quad(lambda x: x*mp.log(u.mu2/(a*(1-x)+b2*x)), [0, 1]))
        longitudinal = B+(u.A(a)+a*(B-Q))/b2
        shifts += ew.C*g2*(2*Q-ew.dim(Q)+longitudinal)
    if shifts.ir:
        raise ValueError("Unexpected IR pole in neutral external shifts")
    return np.array([float(shifts.uv), float(shifts.finite)])



def generate(library, output):
    tensor = ww.tensors(library)
    rows = []
    errors = []
    previous = {}
    lib = ww.ct.CDLL(str(library.resolve()))
    lib.start.argtypes = [ww.ct.c_double]
    lib.start.restype = ww.ct.c_int
    for scale in (1, 2):
        # The wrapper initially sets both integral scales to MZ.
        if scale != 1 and lib.start(ww.z*scale**2) != 113:
            raise ValueError("Use 113-bit COLLIER")
        for name, key in [("ne", "Me"), ("nm", "Mm"), ("nl", "Ml")]:
            m = ew.model[key]
            proper = vertex(tensor, float(m), .6, False)
            other = vertex(tensor, float(m), -.27, True)
            shift = counterterm(scale, m)
            result = proper+shift
            errors.extend([max(abs(proper-other)), abs(result[0])])
            if scale == 2:
                v0, r0 = previous[key]
                errors.extend([max(abs(r0-result)), abs(proper[1]-v0[1]-np.log(4)*v0[0])])
            else:
                previous[key] = proper, result
            rows.append([name, float(m), mz, scale*mz, ww.nu,
                         proper[0].real, proper[1].real, proper[1].imag, *shift,
                         result[0].real, result[1].real, result[1].imag])
    print("Largest error in rotation, routing, UV or scale checks", max(errors))
    if max(errors) > 1.e-12 or not np.isfinite(errors).all():
        raise ValueError("Unstable on-shell reference")
    with output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("channel mass mz mu born vertex_uv vertex_re vertex_im "
                         "ct_uv ct_re uv re im").split())
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("output", type=Path)
    options = parser.parse_args()
    generate(options.library, options.output)
