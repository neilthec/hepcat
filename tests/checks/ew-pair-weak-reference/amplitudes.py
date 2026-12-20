"""Contract the tree and its first variations at fixed external spinors."""
from pathlib import Path
from itertools import product
import csv
import sys
import numpy as np

sys.dont_write_bytecode = True
import shifts as ew
sys.path.insert(0, str(ew.here.parent / "ew-weak-lower-reference"))
import lower

ref = lower.ref
lower.inputs = {k: float(x) for k, x in ew.model.items()}
ref.e, ref.sw, ref.cw, ref.vev = map(float, (ew.e, ew.sw, ew.cw, ew.vev))
lower.mass = dict(Z=float(ew.mz), h=float(ew.mh), W=float(ew.mw))
z, h = float(ew.z), float(ew.h)
mass = {k: float(x[0]) for k, x in ew.fermions.items()}


def values(t):
    return np.array([float(t.uv), float(t.finite.real), float(t.finite.imag)])


def currents(field, energy, cosine, incident):
    """Keep one current per external chirality, for wave function shifts."""
    m, _, q, t = map(float, ew.fermions[field])
    u, v = ref.external(energy/2, m, 1 if incident else cosine)
    row, col = (v, u) if incident else (u, v)
    current = {}
    for particle in ("A", "Z", "h", "chi"):
        terms = []
        for k, _ in ref.polarizations(particle):
            a, b = ref.vertex(particle, k, m, m, q, t)(*col)
            chiral = np.stack([row[0].T.conj() @ a, row[1].T.conj() @ b])
            if not k:
                # The two external spinor columns have orthogonal axes.
                chiral[:, 0, 1] = chiral[:, 1, 0] = 0.
            terms.append(chiral.transpose(0, 2, 1) if incident else chiral)
        current[particle] = np.stack(terms, axis=1)
    return current


def tree(beam, field, energy, cosine):
    first, second = (currents(fermion, energy, cosine, flag)
                     for fermion, flag in ((beam, True), (field, False)))
    s = energy**2

    def cross(a, b, w, d):
        data = np.einsum("amij,bmkl,m->abijkl", first[a], second[b], w)/d
        np.testing.assert_allclose(data.imag, 0., atol=1.e-16)
        return data.real
    transverse = [0, -1, -1, -1]
    time = [1, 0, 0, 0]
    photon = cross("A", "A", transverse, s)
    Z = cross("Z", "Z", transverse, s-z)
    mix = (cross("A", "Z", transverse, s-z)+cross("Z", "A", transverse, s-z))
    Z0 = cross("Z", "Z", time, s-z)
    H = cross("h", "h", [-1], s-h)
    chi = cross("chi", "chi", [-1], s-z)
    divergence = Z0*(1-s/z)
    np.testing.assert_allclose((Z0+chi).sum((0, 1)), divergence.sum((0, 1)),
                               atol=1.e-16, rtol=1.e-13)
    return photon, Z, mix, divergence, H, Z0, chi


def weights(beam, field, gauge, scalar, absorptive):
    c = ew.constants(gauge)

    def wave(p):
        if absorptive:
            dm, L, R = (values(x) for x in ew.external(p, gauge))
        else:
            dm, L, R = (values(c[name+p]) for name in ("dm_", "dL_", "dR_"))
        if scalar:
            return np.broadcast_to((L+R)/2+dm/mass[p], (2, 3))
        return np.stack([L, R])

    # On a vector current both ends carry the same chirality. On a
    # scalar current each end carries a different one.
    return wave(beam)[:, None, :] + wave(field)[None, :, :]


def external(tree, beam, field, gauge, absorptive=False):
    A, Z, _, D, H, Z0, chi = tree
    vector, scalar = (A+Z+D, H) if gauge == "U" else (A+Z+Z0, H+chi)
    return sum(np.einsum("abn,abijkl->nijkl", weights(beam, field, gauge, sc, absorptive), val)
               for sc, val in enumerate((vector, scalar)))


def combine(terms, blocks):
    return sum(np.einsum("n,ijkl->nijkl", coeff, block.sum((0, 1)))
               for coeff, block in zip(terms, blocks))


def linear_counterterm(beam, field, energy, cosine):
    s = energy**2
    c = ew.constants("F")
    A, Z, mix, D, H, Z0, chi = blocks = tree(beam, field, energy, cosine)
    born = (A+Z+D+H).sum((0, 1))
    # The tadpole only changes the potential mass of the neutral scalar.
    # The mass shift due to fixing the gauge equals the vector mass shift.
    terms = [2*c["de"], 2*(c["de"]-c["ds"]-c["dc"])+c["dz"]/(s-z),
             -2*ew.sw*c["ds"]/ew.cw, -2*c["dv"]+c["dh"]/(s-h),
             -2*c["dv"]+(c["dz"]-c["dt"]/ew.vev)/(s-z)]
    parameters = combine(map(values, terms), [A, Z+Z0, mix, H, chi])
    # Local photon-loop vertex term only. This is separated to select
    # the weak part of a local term supplied as an electroweak sum.
    U = float(ew.C*ew.e**2*sum(ew.fermions[f][2]**2 for f in (beam, field)))
    local = -2*U*(A+Z+Z0+2*(H+chi)).sum((0, 1))
    # Keep the absorptive parts discarded by the real on-shell conditions
    # separate. They matter for a top, which can decay to bW.
    cut = [external(blocks, beam, field, gauge, True)[2] for gauge in ("F", "U")]
    return born, parameters + external(blocks, beam, field, "F"), local, cut


if __name__ == "__main__":
    destination = Path(sys.argv[1])
    with destination.open("w", newline="") as out, \
            destination.with_name("feynman-helicity.csv").open("w", newline="") as helicities:
        writer = csv.writer(out, lineterminator="\n")
        fixed = csv.writer(helicities, lineterminator="\n")
        variables = ["channel", "energy", "costheta"]
        components = ["born", "ct_uv", "ct_finite", "qed_local", "absorptive_f", "absorptive_u"]
        writer.writerow(variables+components)
        fixed.writerow(variables+["h1", "h2", "h3", "h4"]+components)
        for pair, energy, cosine in product(("et", "eb", "em", "xt", "xb"), (400, 500, 750),
                                             (-.79, -.64, -.3, 0., .3, .64, .79)):
            B, V, local, cut = linear_counterterm(*pair, energy, cosine)
            weight = (1 if pair[-1] == "m" else 3)*B
            data = [weight*B, *(2*weight*term for term in (V[0], V[1], local, *cut))]
            writer.writerow([pair, energy, cosine, *(np.sum(t)/4 for t in data)])
            if energy == 500 and cosine == .3:
                for idx in np.ndindex(B.shape):
                    signs = [2*i-1 for i in idx]
                    fixed.writerow([pair, energy, cosine, *signs, *(t[idx] for t in data)])
