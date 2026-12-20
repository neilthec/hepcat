#!/usr/bin/env python3
"""Independent all-weak one-loop check in charged-lepton annihilation."""
from functools import lru_cache
from io import StringIO
from itertools import product
from pathlib import Path
import argparse
import csv
import sys

import numpy as np

sys.dont_write_bytecode = True
from amplitudes import combine, external, lower, mass, ref, tree, values
import shifts as ew


@lru_cache(None)
def bosonic(energy):
    """Transverse and longitudinal factors after the on-shell variation."""
    u = ew.unitary
    c = ew.constants("U")
    z, h, s = ew.z, ew.h, ew.mp.mpf(energy)**2
    # Only Zh and its contact contribute to the longitudinal projection.
    # With the vector carrying k, integrate (p.k)^2 via the scalar product
    # identity 2p.k = [(p+k)^2-h] - [k^2-z] + h-z-s.
    B = u.bubble(s, z, h).value
    gap = h-z-s
    moment = (gap**2*B + gap*u.A(z)+(2*s-gap)*u.A(h))/(4*s)
    parallel = u.prefactor*(z*B-moment+u.A(h)/4)/(ew.sw*ew.cw)**2
    return list(map(values, [
        2*c["de"]-u.sigma("AA", s)/s,
        2*(c["de"]-c["ds"]-c["dc"])-(u.sigma("ZZ", s)-c["dz"])/(s-z),
        -2*ew.sw*c["ds"]/ew.cw-u.sigma("AZ", s)/s,
        parallel/z-2*c["dv"],
        -(u.sigma("HH", s)-c["dh"])/(s-h)-2*c["dv"],
    ]))


def records(directory, name="reference"):
    with (ew.here.parent / directory / (name+".csv")).open() as f:
        yield from csv.DictReader(f)


def indexed(directory, name="reference"):
    def key(r):
        return (r.get("sector"), r["field"], float(r["me"]), float(r["energy"]),
                float(r["cosine"]), *(int(r["h"+str(i)]) for i in range(1, 5)))
    return {key(r): r for r in records(directory, name)}


def closed_factors():
    names = ["photon", "weak", "mixing", "longitudinal", "scalar"]
    return {(row["inputs"], int(row["sqrt_s"])):
            [np.array([0., float(row[k+"_re"]), float(row[k+"_im"])]) for k in names]
            for row in records("ew-closed-pair-reference")}


def boxes(tensor, charged, beam, field, energy, cosine):
    """Reuse the separate box test allowing any of the final doublets."""
    me = mass[beam]
    m, partner, charge, t = map(float, ew.fermions[field])
    mi, mf = (0., partner) if charged else (me, m)
    E = energy/2
    initial, anti = ref.external(E, me, 1)
    out, antiout = ref.external(E, m, cosine)
    P = np.array([energy, 0., 0., 0.])
    p1 = np.array([E, 0., 0., np.sqrt(E*E-me*me)])
    p = np.sqrt(E*E-m*m)
    p3 = np.array([E, p*np.sqrt(1-cosine**2), 0., p*cosine])
    s, a, b = energy**2, me**2, m**2
    channels = ("W",) if charged else ("Z", "h")
    result = np.zeros((4, 2, 2, 2, 2, 2), complex)
    for direct in ([t < 0] if charged else [True, False]):
        target = p3 if direct else P-p3
        sign = 1 if direct else -1
        delta = p1-target
        for A, B in product(channels, repeat=2):
            ma, mb = lower.mass[A], lower.mass[B]
            moments = [
                tensor([-P, -target], [s, b, b], [ma, mb, mf]),
                tensor([-P, -p1], [s, a, a], [ma, mb, mi]),
                tensor([-P], [s], [ma, mb]),
                tensor([-p1, -P, -target], [a, a, b, b, s, -delta @ delta], [ma, mi, mb, mf]),
            ]
            for (i, x), (j, y) in product(lower.polarizations(A), lower.polarizations(B)):
                near, far = ((A, i), (B, j)) if direct else ((B, j), (A, i))
                start = lower.endpoint((A, i), initial, p1, -1, me, mi, me, -1, .5 if charged else -.5)
                end = lower.endpoint((B, j), anti, P-p1, 1, me, me, mi, -1, -.5)
                left = lower.endpoint(near, out, p3, -1, m, m, mf, charge, t)
                right = lower.endpoint(far, antiout, P-p3, 1, m, mf, m, charge, -t if charged else t)
                hi, qi = lower.shifted(lower.divide(end, start, mi), p1, -1)
                hf, qf = lower.shifted(lower.divide(left, right, mf), sign*target, -sign)
                for accum, integral, (first, second) in zip(result, moments,
                        ((qi, hf), (hi, qf), (qi, qf), (hi, hf))):
                    accum += x*y*np.einsum("aji,vab,bkl->vijkl", first, integral, second)
    result /= 16*np.pi**2
    np.testing.assert_allclose(result[:, 0].imag, 0., atol=1.e-16)
    return np.stack([result[:, 0].real, result[:, 1].real, result[:, 1].imag], axis=1)


def component(row, k):
    return np.array([float(row[k+"_"+c]) for c in ("uv", "re", "im")])


def generate(tensor):
    closed = closed_factors()
    four = indexed("ew-weak-box-reference")
    lower_rows = indexed("ew-weak-lower-reference")
    ffb = indexed("ew-weak-vertex-reference")
    shift = indexed("ew-weak-vertex-reference", "rational")
    bbf = indexed("ew-boson-vertex-reference")
    keys = ["field", "me", "energy", "cosine", "h1", "h2", "h3", "h4", "born"]
    cols = [k+"_"+c for k in ("bosonic", "external", "closed", "weak")
            for c in ("uv", "re", "im") if k != "closed" or c != "uv"]
    out = StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(keys+cols)
    worst = 0.
    for field, beam, (energy, cosine) in product(("t", "b", "m"), ("e", "x"),
                                                 ((400, -.64), (500, .3), (750, .79))):
        blocks = tree(beam, field, energy, cosine)
        born = (blocks[0]+blocks[1]+blocks[3]+blocks[4]).sum((0, 1))
        insert = combine(bosonic(energy), blocks)
        ends = external(blocks, beam, field, "U")
        flavor = "model1" if beam == "e" else "heavy"
        sea = combine(closed[(flavor, energy)], blocks)
        data = {name: boxes(tensor, name == "charged", beam, field, energy, cosine)
                for name in ("neutral", "charged")}
        for idx in np.ndindex((2,)*4):
            key = field, mass[beam], energy, cosine, *(2*i-1 for i in idx)
            J, L, K = (x[(slice(None), *idx)] for x in (insert, ends, sea))
            total = J+L+K
            for sector, results in data.items():
                ix = (sector, *key)
                box = results[(slice(None), slice(None), *idx)]
                if field != "m":
                    old = four[(None, *key)]
                    np.testing.assert_allclose(born[idx], float(old["born"]), atol=2.e-16)
                    expected = [component(lower_rows[ix], k) for k in ("upper", "lower", "both")]
                    expected.append([0., float(old[sector+"_re"]), float(old[sector+"_im"])])
                    np.testing.assert_allclose(box, expected, atol=1.e-16, rtol=2.e-12)
                total += box.sum(0)
                for leg in ("incident", "outgoing"):
                    total += component(ffb[ix], leg+"_full")
                    total[1] += float(shift[ix][leg+"_shift"])
                    total += component(bbf[ix], leg+"_continued")
            if not np.isfinite(total).all() or abs(total[0]) > 5.e-15:
                raise ArithmeticError(f"Unresolved weak amplitude at {key}: {total}")
            worst = max(worst, abs(total[0]))
            writer.writerow([*key, born[idx], *J, *L, *K[1:], *total])
    print(f"Maximum absolute residual UV pole {worst:.3g}")
    return out.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(generate(lower.tensors(args.library, float(ew.z))))
