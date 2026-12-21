#!/usr/bin/env python3
"""Direct two-component Feynman calculation of l- l+ -> q qbar at virtual QCD order."""
import argparse
import csv
from itertools import product
from math import acosh, pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent/"ew-pair-nlo-reference"))
import photons

ref = photons.ref
v = photons.v


def generate(library, output):
    model = (here.parents[2]/"models/vars1.mdl").read_text()
    par = {k.strip(): float(x) for k, x, *_ in
           (row.split("|") for row in model.splitlines()[3:] if "|" in row)}
    ref.e, ref.sw, mw = par["EE"], par["SW"], par["MW"]
    ref.cw = sqrt(1-ref.sw**2)
    mz, ref.vev = mw/ref.cw, 2*ref.sw*mw/ref.e
    v.mass = dict(A=0., Z=mz, chi=mz, h=par["Mh"])
    tensor = photons.library(library, mz*mz)
    weights = 4*par["GG"]**2/3
    names = dict(e="Me", m="Mm", l="Ml", t="Mtp", b="Mb",
                 c="Mc", s="Ms", u="Mu", d="Md")
    rows, checks = [], []
    for beam, field, (energy, cosine) in product("eml", "udcsbt", [(500, .4), (800, -.27)]):
        initial = (par[names[beam]], -1., -.5)
        m = par[names[field]]
        final = (m, 2/3, .5) if field in "uct" else (m, -1/3, -.5)
        trees = photons.exchange(initial, final, energy, cosine)
        born = trees.sum(axis=0)
        # Only the two outer couplings on the quark vertex change.
        # The A, Z, neutral scalar and Higgs insertions stay unchanged.
        amps = photons.vertex(tensor, initial, final, energy, cosine, 1, trees)
        uv, ir, finite = amps*(weights/(ref.e*final[1])**2)
        chi = energy**2/(2*m*m)-1
        pole = weights/(8*pi*pi)*((acosh(chi)-1j*pi)/sqrt(1-1/chi**2)-1)
        scale = np.linalg.norm(born)
        checks.append((abs(uv).max()/scale, abs(ir-pole*born).max()/scale))
        for spin in np.ndindex(born.shape):
            rows.append((beam, field, energy, cosine, mz, *(2*i-1 for i in spin), born[spin],
                         ir[spin].real, ir[spin].imag, finite[spin].real, finite[spin].imag))
    errors = np.max(checks, axis=0)
    print(len(rows), "spins. Max UV residual, soft pole residual / Born norm", *errors)
    if len(rows) != 576 or not np.isfinite(errors).all() or np.max(errors)>1.e-12:
        raise ArithmeticError("Incomplete virtual check")
    with output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("beam field energy cosine mu h1 h2 h3 h4 born ir_re ir_im re im".split())
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("table", type=Path)
    args = parser.parse_args()
    generate(args.library, args.table)
