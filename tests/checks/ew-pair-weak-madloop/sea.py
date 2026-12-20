#!/usr/bin/env python3
"""Restore closed fermion loops for the complete nonphotonic real interference."""
import argparse
import csv
from math import log
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
import weak
import assemble
SEA = HERE.parent/'ew-fermion-pair-madloop'
sys.path.insert(0, str(SEA))
import closed
from subtraction import mp, R, half, third, constants, parameters


def born_square(p, field, energy, cosine, inputs):
    """Vary the closed-loop inputs at fixed external mass and direction."""
    e, w, z, h, tad = inputs
    s = R(energy)**2
    mi, mf = R(p['Me']), R(p[weak.boxes.FINAL[field][1]])
    q, t, color = {'t': (2*third, half, 3), 'b': (-third, -half, 3),
                   'm': (-1, -half, 1)}[field]
    bi, bf = 1-4*mi**2/s, 1-4*mf**2/s
    x = mp.sqrt(bi*bf)*R(cosine)
    sw2 = 1-w/z
    Z = e**2/(sw2*(1-sw2)*(s-z))
    vi, ai = sw2-half/2, half/2
    vf, af = t/2-q*sw2, -t/2
    vv = -e**2*q/s + Z*vi*vf
    va, av, aa = Z*vi*af, Z*ai*vf, Z*ai*af
    y = e**2*mi*mf/(4*sw2*w)
    ss, pp = -y/(s-h), -2*t*y/(s-z-tad)
    return color*(s**2*(vv**2*(3-bi-bf+x*x) + va**2*(2*bf-bi*bf+x*x)
                        + av**2*(2*bi-bi*bf+x*x) + aa**2*(bi*bf+x*x)
                        + ss**2*bi*bf + 4*x*(vv*aa+va*av))
                  + (s*pp-4*mi*mf*aa)**2 - 8*mi*mf*s*x*ss*vv)


def tree_and_shifts(p, field, energy, cosine, shifts):
    inputs = (*parameters(p)[:4], R(0))

    def derivative(direction):
        def changed(t):
            return born_square(p, field, energy, cosine,
                               [x+t*d for x, d in zip(inputs, direction)])
        return mp.diff(changed, R(0))

    return [float(born_square(p, field, energy, cosine, inputs)),
            *(float(derivative(d)) for d in shifts)]


def generate(field, reuse):
    name = 'closed'+field
    if not reuse:
        particles = weak.boxes.FINAL[field][0]
        closed.pair.generate(name, ['import model Closedneutral-full',
            f'generate e- e+ > {particles} [virt=QED] --loop_filter=n==2'])
    folder = weak.compile_probe(name, 'closed', field)
    # The independent model explicitly replicates colors on internal quark
    # lines. The final color sum for a bottom quark remains to be applied.
    color = 3 if field == 'b' else 1
    for beam in ('e', 'x') if field=='b' else ('e',):
        p = closed.parameters(beam)
        shifts = [constants(p, pole) for pole in (True, False)]
        raw = weak.sample(folder, p, 4)
        rev = weak.sample(folder, p, 5)
        scale = weak.sample(folder, dict(p, MU_R=2*p['MU_R']), 4)
        for point in weak.boxes.POINTS:
            energy, cosine = point
            b, d, pole, real = [x*color for x in raw[point]]
            born, uv, finite = tree_and_shifts(p, field, energy, cosine, shifts)
            err = max(abs(b-born), abs(d), abs(pole+uv),
                      abs(color*scale[point][-1]-real-log(4)*pole),
                      *(color*abs(x-y) for x,y in zip(raw[point],rev[point])))
            if err > 1.e-12*born:
                raise ValueError(f'Unstable closed fermion term at {field} {point}: {err/born}')
            yield [beam+field, energy, cosine, p['MU_R'], b, d, pole, real, uv,
                   finite, pole+uv, real+finite]


def combine():
    terms = {assemble.index(r):r for source in [SEA/'neutral.csv', 'closed.csv']
             for r in assemble.rows(source) if r['channel'] in ('et', 'xt', 'eb', 'xb', 'em')}
    if len(terms) != 105:
        raise ValueError('Missing closed-loop terms')
    with Path('combined.csv').open('w') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow('channel energy costheta mu born double_pole single_pole finite'.split())
        for w in assemble.rows('averaged.csv'):
            key = assemble.index(w)
            c = terms.pop(key)
            if c['mu'] != w['mu'] or abs(c['born']-w['born'])>1.e-12*w['born']:
                raise ValueError('Incompatible samples at '+str(key))
            writer.writerow([*key, w['mu'], w['born'], w['double_pole']+c['double_pole'],
                             w['single_pole']+c['renormalized_pole'], w['finite']+c['finite']])
        if terms:
            raise ValueError('Incomplete grid')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reuse', action='store_true')
    parser.add_argument('--combine-only', action='store_true')
    args = parser.parse_args()
    if not args.combine_only:
        os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                          OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                          PYTHONDONTWRITEBYTECODE='1')
        if not args.reuse:
            closed.private_model('neutral')
        with Path('closed.csv').open('w') as stream:
            writer = csv.writer(stream, lineterminator='\n')
            writer.writerow('channel energy costheta mu born double_pole bare_pole bare_finite '
                            'ct_pole ct_finite renormalized_pole finite'.split())
            for field in ('b', 'm'):
                writer.writerows(generate(field, args.reuse))
    combine()


if __name__ == '__main__':
    main()
