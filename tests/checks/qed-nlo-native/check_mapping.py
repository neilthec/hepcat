#!/usr/bin/env python3
"""Check fixed-beam recoil kinematics and normalization using MG's own boosts.

Requires NumPy and gfortran. Run with the path to an MG5_aMC 3.8.1 tree.
"""
import argparse
import ctypes as ct
from itertools import product
from math import gamma, pi, sqrt
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np

from fixed_beam import adapt_isr

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "csource/qed_nlo"))
from channels import FIVE, SIX, SEVEN, kinematics

# Smooth both endpoints before applying the quadrature.
nodes, weights = np.polynomial.legendre.leggauss(30)
RULE = tuple(((1 - np.cos(t))/2, w*pi*np.sin(t)/4)
             for t, w in zip((nodes + 1)*pi/2, weights))


def volume(energy, masses):
    """Split off the first leg, opposite to the fixed_decay order."""
    n = len(masses)
    if not any(masses):
        return energy**(2*n-4) / (2*(4*pi)**(2*n-3)*gamma(n)*gamma(n-1))
    if n == 2:
        a, b = masses
        return sqrt((energy**2-(a+b)**2)*(energy**2-(a-b)**2))/(8*pi*energy**2)
    lo, hi = sum(masses[1:])**2, (energy-masses[0])**2
    value = 0.
    for x, w in RULE:
        remainder = sqrt(lo+x*(hi-lo))
        value += w * volume(energy, (masses[0], remainder)) * volume(remainder, masses[1:])
    return value * (hi-lo)/(2*pi)


def compile_mapping(mg, folder):
    src = mg / 'Template/NLO/SubProcesses'
    sub = folder / 'SubProcesses'
    sub.mkdir()
    for name in ('genps_fks.f', 'fks_Sij.f', 'fks_singular.f'):
        shutil.copyfile(src / name, sub / name)
    adapt_isr(folder)
    text = (sub / 'genps_fks.f').read_text()
    boost = text[text.index('      subroutine boost_born_momenta_noevpr'):
                 text.index('      subroutine compute_flux')]
    boost = boost.replace("      include 'nexternal.inc'", "").replace(
        "      include 'genps.inc'", "      integer nexternal, nincoming\n"
        "      parameter(nexternal=8,nincoming=2)")
    source = folder / 'mapping.f'
    source.write_text(text[text.index('      subroutine fixed_decay'):] + '\n' + boost)
    lib = folder / 'mapping.so'
    subprocess.run(['gfortran', '-O2', '-fPIC', '-shared', '-ffixed-line-length-none',
                    source, mg / 'HELAS/mom2cx.F', src / 'boostwdir2.f', '-o', lib], check=True)
    native = ct.CDLL(str(lib))
    for routine in (native.fixed_decay_, native.boost_born_momenta_noevpr_):
        routine.restype = None
        routine.argtypes = [ct.c_void_p]*6
    return native


def check(native):
    rng = np.random.default_rng(24681)

    def sample(energy, masses, point=(), xi=None):
        x = rng.random(99)
        for j, (t, _) in enumerate(point):
            x[3*j] = t
        # The generated boost has eight slots. Unused daughters are zero.
        m = np.array([0., 0., *masses], dtype='d')
        p = np.zeros((7, 4), dtype='d')
        n = ct.c_int(len(m))
        rest = energy if xi is None else energy*sqrt(1-xi)
        weight = ct.c_double()
        native.fixed_decay_(x.ctypes.data, ct.byref(n), ct.byref(ct.c_double(rest)),
                            m.ctypes.data, p.ctypes.data, ct.byref(weight))
        # At nested quadrature endpoints the available invariant mass
        # can round to the threshold itself. MadFKS rejects these events
        # with zero weight, leaving the daughter array incomplete.
        if weight.value == 0. and point:
            parent = rest
            for j, i in enumerate(range(len(masses) - 1, 0, -1)):
                lo, hi = sum(masses[:i])**2, (parent - masses[i])**2
                daughter = (sqrt(lo + point[j][0]*(hi-lo)) if i > 1 else masses[0])
                if parent <= masses[i] + daughter:
                    return 0.
                parent = daughter
            raise ValueError(f'Unexpected zero weight for {masses}, {point}')
        if xi is not None:
            out = np.zeros((8, 4), dtype='d')
            k = xi*energy/2
            out[-1] = [k, .6*k, 0., .8*k]
            native.boost_born_momenta_noevpr_(
                p.ctypes.data, out.ctypes.data, ct.byref(ct.c_double(xi)), ct.byref(ct.c_int(8)),
                ct.byref(ct.c_double(energy**2)), ct.byref(ct.c_double(rest**2)))
            p = out
        daughters = p[2:len(m)]
        residual = p[2:].sum(axis=0) - np.array([energy, 0., 0., 0.])
        shell = daughters[:, 0]**2 - (daughters[:, 1:]**2).sum(axis=1) - m[2:]**2
        if not (np.abs(residual).max() < 1e-10 and np.abs(shell).max() < 1e-10):
            raise ValueError(f'Invalid recoil for {masses}, xi={xi}')
        return weight.value * np.prod([w for _, w in point]) / (2*pi)**(3*len(masses)-4)

    for channel in ('eEaa', 'eaea', 'aaeE') + FIVE + SIX + SEVEN:
        energy, _ = kinematics(SimpleNamespace(mass=1., roots=None), channel)
        masses = tuple(int(c != 'a') for c in channel[2:])
        expected = volume(energy, masses)
        calculated = sum(sample(energy, masses, point)
                         for point in product(RULE, repeat=len(masses)-2))
        if not abs(calculated/expected - 1) < 1e-9:
            raise ValueError(f'Phase-space volume differs for {channel}')
        max_xi = 1 - (sum(masses)/energy)**2
        for xi in [0., *rng.random(500)*max_xi]:
            sample(energy, masses, xi=xi)
        print(f'{channel} passed, relative volume error {calculated/expected - 1:.3g}')

    # Add the photon measure, including solid angle, to the Born volume.
    for n in (2, 3, 4, 5):
        energy = 2.5
        real = sum(sample(energy, [0.]*n, point, xi) * w * energy**2 * xi / (16*pi**2)
                   for xi, w in RULE for point in product(RULE, repeat=n-2))
        if not abs(real/volume(energy, [0.]*(n+1)) - 1) < 1e-9:
            raise ValueError(f'Incorrect real-emission normalization for {n+1} photons')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    with TemporaryDirectory() as tmp:
        check(compile_mapping(parser.parse_args().mg.resolve(strict=True), Path(tmp)))
