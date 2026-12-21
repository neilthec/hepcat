#!/usr/bin/env python3
"""Independent Feynman parameter evaluation of h -> AA, ZA, GG."""
import csv
from pathlib import Path
import sys

from mpmath import mp

here = Path(__file__).resolve().parent


def integrand(s, z, kind):
    """Fold y about 1/2 after setting x=(1-y)u and integrating over u."""
    def value(y):
        w = y*(1-y)
        a = 1-z*w
        b = (s-z)*w
        c = 1-s*w
        if not (w and a and c):
            return 0
        # The two logarithms carry the same infinitesimal negative part.
        # Keep each branch separately. Near b=0 use the Taylor series.
        if abs(b) < abs(a)*mp.mpf("1e-12"):
            r = b/a
            U = (1+r/2+r*r/3+r**3/4)/a
            X = (mp.mpf(".5")+r/3+r*r/4+r**3/5)/a
        else:
            U = (mp.log(abs(a/c))+mp.j*mp.pi*(int(c<0)-int(a<0)))/b
            X = (a*U-1)/b
        # After folding, 1,x,y,xy give U, (1-2w)X, 2wU and wX.
        if kind == "fermion":
            return 4*(4*w*X-U)
        return (U, (1-2*w)*X, 2*w*U, w*X)[kind]
    return value


def split(s, z):
    # Integrable branch points for the real logarithms.
    roots = [2/(r*(1+mp.sqrt(1-4/r))) for r in (s, z) if r>4]
    return [0, *sorted(roots), mp.mpf(".5")]


def vector(s, z):
    one, x, y, xy = [mp.quad(integrand(s, z, k), split(s, z)) for k in range(4)]
    # Feynman gauge with W, charged scalars and ghosts. Group the
    # orientations of each topology after the spin contractions.
    t = z-1
    a = 2*(4*one+x+y-10*xy)
    c = (4*one-2*y-4*x-xy)-t*(4*one-2*x-4*y-xy)
    e = 2*t*(xy-2*y)-(1-t)*(xy-2*x)
    scalar = -2*s*(1-t)*xy
    ghost = 2*xy
    return a+c+e+scalar+ghost


def calculate(precision):
    with mp.workdps(precision):
        table = (here.parents[2]/"models"/"vars1.mdl").read_text()
        model = {k.strip(): mp.mpf(x) for k, x, *_ in
                 (line.split("|") for line in table.splitlines()[3:] if "|" in line)}
        sw, mw, mh = model["SW"], model["MW"], model["Mh"]
        cw = mp.sqrt(1-sw**2)
        mz = mw/cw
        data = {}
        for field, key in (("t","Mtp"), ("b","Mb"), ("c","Mc"), ("s","Ms"),
                           ("u","Mu"), ("d","Md"), ("e","Me"), ("m","Mm"), ("l","Ml")):
            mass = model[key]
            s, z = (mh/mass)**2, (mz/mass)**2
            up = field in "uct"
            quark = field in "uctdsb"
            n = 3 if quark else 1
            t = mp.mpf(".5") if up else mp.mpf("-.5")
            q = t+(mp.mpf(1)/6 if quark else mp.mpf("-.5"))
            aa = mp.quad(integrand(s, 0, "fermion"), split(s, 0))
            za = mp.quad(integrand(s, z, "fermion"), split(s, z))
            data["aa", field] = n*q*q*aa
            data["za", field] = n*q*(t-2*q*sw**2)*za/(2*sw*cw)
            if quark:
                data["gg", field] = aa/2
        data["aa", "W"] = vector((mh/mw)**2, 0)
        data["za", "W"] = (cw/sw)*vector((mh/mw)**2, (mz/mw)**2)
        for channel in ("aa", "za", "gg"):
            data[channel, "total"] = mp.fsum(x for (k, _), x in data.items() if k == channel)
        return data


def generate(output):
    mp.dps = 45
    first, final = calculate(32), calculate(45)
    error = max(abs(first[k]-x)/abs(x) for k, x in final.items())
    print("Maximum relative change at 32 and 45 digits", mp.nstr(error, 6))
    if not mp.isfinite(error) or error > mp.mpf("1e-18"):
        raise ArithmeticError("Recheck integration")
    with output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("channel", "field", "re", "im"))
        for (channel, field), x in final.items():
            writer.writerow((channel, field, mp.nstr(x.real, 22), mp.nstr(x.imag, 22)))


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
