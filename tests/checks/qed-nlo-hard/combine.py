"""Compare the two explicit slicing cuts with the local-subtraction calculation.
Reads only standalone MadGraph real samples and MadLoop angular tables.
Run after slice.py for each reaction. Units are GeV and pb.
"""
from pathlib import Path
from math import sqrt, pi
import argparse
import numpy as np

TABLES = {'inv': 'aaeE', 'ann': 'eEaa', 'com': 'eaea', 'ee': 'eeee', 'ep': 'eEeE'}
CUTS = np.array([1.e-4, 1.e-5])
E = 2.5
ALPHA = 1/137.035999084
X, W = np.polynomial.legendre.leggauss(80)
X, W = (1 + X) / 2, W / 2


def pair_integral(legs, z):
    """Average the soft kernel in d dimensions through its finite part."""
    m = np.array([float(k != 'a') for k in legs])
    energies = (E**2 + m - m[[1, 0, 3, 2]]) / (2*E)
    p = np.sqrt(energies**2-m)
    velocities = np.array([[0, 1], [0, -1], [sqrt(1-z*z), z],
                           [-sqrt(1-z*z), -z]]) * (p/energies)[:, None]
    charges = np.array([{'e': -1, 'E': 1, 'a': 0}[k] for k in legs]) * [-1, -1, 1, 1]
    pole = offset = 0.
    for a, v in zip(charges, velocities):
        for b, u in zip(charges, velocities):
            if a*b == 0:
                continue
            t = np.linalg.norm(X[:, None]*(v-u) + u, axis=1)
            coeff = -ALPHA/(2*pi)*a*b*(1-v@u)*W/(1-t*t)
            pole += coeff.sum()
            offset += coeff @ (np.arctanh(t)/t)
    symmetry = 2 if legs[2] == legs[3] else 1
    flux = 389379660*p[2]/(p[0]*32*pi*E**2*symmetry)
    return flux, pole, offset


def combine(virtual, hard):
    print("legs\tcut\tborn_pb\tvirtual_plus_soft_pb\thard_pb\ttotal_pb\tstat_pb")
    for name, legs in TABLES.items():
        rows = np.loadtxt(virtual/(name+'.tsv'), skiprows=1)
        limit = .8 if name in ('ee','ep') else 1.
        if rows.shape not in ((16, 6), (32, 6)) or not np.all(np.isfinite(rows)):
            raise ValueError("Invalid MadLoop table for "+legs)
        z, w = np.polynomial.legendre.leggauss(len(rows))
        np.testing.assert_allclose(rows[:, :2], limit*np.column_stack((z,w)), atol=2.e-14)
        tree = 0.
        vs = np.zeros(2)
        for z, w, born, finite, pole, double in rows:
            flux, ratio, offset = pair_integral(legs, z)
            if double != 0 or abs(pole-ratio*born) > 1.e-10*born:
                raise ValueError("IR pole mismatch for "+legs)
            tree += flux*w*born
            # Sharp soft cut. There is no linear profile in this check.
            vs += flux*w*(finite+2*born*(ratio*np.log(2*CUTS)-offset))
        samples = np.loadtxt(hard/({'ee': 'moller', 'ep': 'bhabha'}.get(name, name)+'.hard'))
        if samples.ndim != 2 or samples.shape[1] != 2 or not np.all(np.isfinite(samples)):
            raise ValueError("Need independent scrambles for "+legs)
        for cut, v, r, err in zip(CUTS, vs, samples.mean(axis=0),
                                  samples.std(axis=0, ddof=1)/sqrt(len(samples))):
            print(legs, cut, tree, v, r, tree+v+r, err, sep='\t')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('virtual', type=Path)
    parser.add_argument('hard', type=Path)
    args = parser.parse_args()
    combine(args.virtual, args.hard)
