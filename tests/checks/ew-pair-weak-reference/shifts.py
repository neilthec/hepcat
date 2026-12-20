"""Conventional weak on-shell counterterms in two gauge prescriptions."""
import csv
from functools import lru_cache
from pathlib import Path
import sys

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "ew-reference"))
from unitary import Bosons, Terms, Unitary, mp
# The separate weak-box tests use a module with the same short name.
sys.modules.pop("reference")
sys.path.pop(0)

mp.mp.dps = 55
table = here.parents[2] / "models" / "vars1.mdl"
model = {k.strip(): mp.mpf(x) for k, x, *_ in
         (line.split("|") for line in table.read_text().splitlines()[3:] if "|" in line)}
e, sw, mw, mh = (model[k] for k in ("EE", "SW", "MW", "Mh"))
cw = mp.sqrt(1-sw**2)
mz = mw/cw
w, z, h = mw**2, mz**2, mh**2
vev = 2*mw*sw/e
C = 1/(16*mp.pi**2)
fermions = {
    "t": (model["Mtp"], model["Mb"], mp.mpf(2)/3, .5),
    "b": (model["Mb"], model["Mtp"], -mp.mpf(1)/3, -.5),
    "e": (model["Me"], 0, -1, -.5),
    "x": (mp.mpf(35), 0, -1, -.5),
    "m": (model["Mm"], 0, -1, -.5),
}
linear = Bosons(mz, mw, mh, 4*mp.pi/e**2)
unitary = Unitary(mz, mw, mh, 4*mp.pi/e**2)


def dim(t):
    return 4*t - 2*t.uv


@lru_cache(None)
def external(field, gauge):
    """Weak residue and pole mass from the pole and slope of the open line."""
    m, n, charge, t = fermions[field]
    s = m*m
    left = right = scalar = drift = Terms()
    for name, b, f, L, R in (
            ("W", w, n, e/(mp.sqrt(2)*sw), 0),
            ("Z", z, m, e*(t-charge*sw**2)/(sw*cw), -e*charge*sw/cw),
            ("h", h, m, m/vev, m/vev)):
        a = f*f
        loop = unitary.bubble(s, a, b)
        A, B, dB = unitary.A, loop.value, loop.slope
        # The integrated fermion momentum is Q times the external momentum.
        Q = ((s+a-b)*B+A(b)-A(a))/(2*s)
        dQ = (B+(s+a-b)*dB-2*Q)/(2*s)
        if name == "h":
            l, r, u = -L*L*Q, -R*R*Q, -L*R*f*B
            dl, dr, du = -L*L*dQ, -R*R*dQ, -L*R*f*dB
        else:
            # Two-component contractions with the metric. The local
            # contribution from the trace must precede pole subtraction.
            l, r = L*L*(2*Q-dim(Q)), R*R*(2*Q-dim(Q))
            dl, dr = L*L*(2*dQ-dim(dQ)), R*R*(2*dQ-dim(dQ))
            u, du = L*R*f*dim(B), L*R*f*dim(dB)
            if gauge == "F":
                # The two signs give the pseudoscalar for a neutral vertex.
                x, y = f*L-m*R, f*R-m*L
                l, r, u = l-x*x*Q/b, r-y*y*Q/b, u-x*y*f*B/b
                dl, dr, du = dl-x*x*dQ/b, dr-y*y*dQ/b, du-x*y*f*dB/b
            else:
                # Project the two momentum factors onto the external
                # momentum using 2 p.q = p^2 + q^2 - k^2. Keep the
                # one-denominator integrals from both inverse factors.
                scalar_part = b*B + A(a)
                vector_part = scalar_part - (s-a)*(B-Q)
                derivative = b*dB - (B-Q) - (s-a)*(dB-dQ)
                l, r = l+L*L*vector_part/b, r+R*R*vector_part/b
                dl, dr = dl+L*L*derivative/b, dr+R*R*derivative/b
                u, du = u-L*R*f*scalar_part/b, du-L*R*f*dB
        left += l
        right += r
        scalar += u
        drift += s*(dl+dr)+2*m*du
    return -C*(m*(left+right)/2+scalar), C*(left+drift), C*(right+drift)


@lru_cache(None)
def constants(gauge):
    if gauge not in ("F", "U"):
        raise ValueError("Unknown gauge")
    t = (linear if gauge == "F" else unitary).counterterms()
    shifts = dict(de=t["de_over_e"], ds=t["ds_over_s"], dc=t["dc_over_c"],
                  dv=t["dv_over_v"], dw=t["dM2_W"], dz=t["dM2_Z"], dh=t["dM2_H"])
    A = unitary.A
    vectors = 2*w*A(w)+z*A(z)
    scalars = 3*A(h)+(2*A(w)+A(z) if gauge == "F" else 0)
    shifts["dt"] = -C*(dim(vectors)-vectors+h*scalars/2)/vev
    for f in fermions:
        shifts["dm_"+f], shifts["dL_"+f], shifts["dR_"+f] = external(f, gauge)
    return {k: Terms(x.uv, x.ir, mp.re(x.finite)) for k, x in shifts.items()}


def check():
    a, b = constants("F"), constants("U")
    # Only the top has an open weak threshold. The imaginary difference
    # of its left residues has a single two-body discontinuity.
    m, n, _, _ = fermions['t']
    x = m*m - n*n - w
    cut = C*e**2*x*mp.pi*mp.sqrt(x*x-4*n*n*w)/(2*sw**2*w*m*m)
    for f in fermions:
        for i, (j, k) in enumerate(zip(external(f, 'F'), external(f, 'U'))):
            expected = cut if f == 't' and i == 1 else 0
            if abs(mp.im(j.finite-k.finite)-expected) > mp.mpf('1e-35'):
                raise ArithmeticError(f'External discontinuity mismatch for {f}')
    goldstone = C*(2*unitary.A(w)+unitary.A(z))/vev**2
    for label, factor in [("de", 0), ("ds", 0), ("dc", 0), ("dv", .5), ("dw", w),
                          ("dz", z), ("dh", 3*h/2), ("dt", -vev*h/2),
                          *(("dm_"+f, spec[0]/2) for f, spec in fermions.items())]:
        error = a[label]-b[label]-factor*goldstone
        if max(abs(error.uv), abs(error.finite), abs(error.ir)) > mp.mpf("1e-35"):
            raise ArithmeticError(f"Gauge convention mismatch for {label}, difference {error}")


if __name__ == "__main__":
    check()
    with Path(sys.argv[1]).open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["gauge", "name", "uv", "finite"])
        for gauge in ("F", "U"):
            for name, shift in constants(gauge).items():
                if shift.ir:
                    raise ArithmeticError(f"Unexpected IR pole in {name}")
                writer.writerow([gauge, name, mp.nstr(shift.uv, 28), mp.nstr(shift.finite, 28)])
