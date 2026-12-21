#!/usr/bin/env python3
"""Cut of the charged-current contribution to an external fermion residue."""
import csv
import sys

sys.dont_write_bytecode = True
from decay_shifts import R, mp, weak


def cut(m, n):
    """Analytic imaginary left residues. The couplings are real and CKM is unity."""
    s, a, w = m*m, n*n, weak.w
    if s < (n+weak.mw)**2:
        return R(0), R(0), R(0)
    if s == (n+weak.mw)**2:
        raise ValueError('The derivative is singular at the two-body threshold')
    k = weak.e**2/(32*mp.pi**2*weak.sw**2)
    gap = mp.sqrt((s-a-w)**2-4*a*w)
    B = mp.pi*gap/s
    dB = mp.pi*(s*(a+w)-(a-w)**2)/(s*s*gap)
    Q = (s+a-w)*B/(2*s)
    dQ = (B+(s+a-w)*dB-2*Q)/(2*s)
    # Keep the external mass in the scalar coupling fixed in d/dp².
    f = -(2+a/w)*Q-s*(2+(a+s)/w)*dQ+2*s*a*dB/w
    u = -2*Q+B-(s-a)*(B-Q)/w
    u += s*(-2*dQ+dB-(B-Q)/w-(s-a)*(dB-dQ)/w)
    return k*f, k*u, k*(s-a-w)*B/w


def main():
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow('field mass partner_mass mw imag_left_F imag_left_U imag_F_minus_U'.split())
    for field in ('e','m','l','u','d','s','c','b','t'):
        mass, partner = weak.fermions[field][:2]
        f, u, difference = cut(mass, partner)
        # Re-evaluate the two conventional self-energies, including neutral
        # exchanges, with the independent scalar bubble and slope functions.
        F = [mp.im(t.finite) for t in weak.external(field, 'F')]
        U = [mp.im(t.finite) for t in weak.external(field, 'U')]
        for error in (f-F[1], u-U[1], f-u-difference, F[2]-U[2], F[0]-U[0]):
            if not mp.isfinite(error) or abs(error) > R('1e-30'):
                raise ValueError('Inconsistent residue for '+field)
        writer.writerow([field, *map(float, (mass, partner, weak.mw, f, u, difference))])


if __name__ == '__main__':
    main()
