"""Contract an unsquared CalcHEP 3.9.2 QED tree list with Dirac matrices."""
from functools import lru_cache
from itertools import permutations, product
from math import factorial
import numpy as np

METRIC = np.array([1., -1., -1., -1.])
IDENTITY = np.eye(4)
GAMMA0 = np.diag([1., 1., -1., -1.])
ZERO = np.zeros((2, 2))
PAULI = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
GAMMA = np.stack([GAMMA0] + [np.block([[ZERO, s], [-s, ZERO]]) for s in PAULI])


def slash(vector):
    return np.einsum('...m,m,mij->...ij', vector, METRIC, GAMMA)


def spinors(momentum, electron, mass):
    energy, px, py, pz = momentum
    boost = np.array([[pz, px-1j*py], [px+1j*py, -pz]])/(energy+mass)
    blocks = (np.eye(2), boost) if electron else (boost, np.eye(2))
    return np.vstack(blocks).T * np.sqrt(energy+mass)


def polarizations(momentum):
    direction = momentum[1:]/np.linalg.norm(momentum[1:])
    axis = np.eye(3)[np.argmin(np.abs(direction))]
    first = np.cross(direction, axis)
    first /= np.linalg.norm(first)
    return np.array([[0, *first], [0, *np.cross(direction, first)]])


def labeled_trees(records, n, pairs):
    """Decode CalcHEP prefix order and attach every identical final-state labeling."""
    photons = n-2*pairs
    incoming = ['e', 'E', 'E', 'e'] if pairs == 2 else ['e', 'E'] * pairs
    physical = incoming[:2] + [{'e':'E', 'E':'e'}[s] for s in incoming[2:]] + ['A']*photons
    labels = [[i for i in range(2, n) if physical[i] == name] for name in ['e', 'E', 'A']]
    trees = []
    for row in records:
        if row[0] != -6:
            raise ValueError('Unexpected root particle')
        for electron, positron, photon in product(*(permutations(group) for group in labels)):
            tokens = iter(row[1:])
            final = {6:iter(electron), 7:iter(positron), 3:iter(photon)}
            first_leaf = True

            def child():
                nonlocal first_leaf
                tag = next(tokens)
                if tag < 0:
                    return (-tag, child(), child())
                if first_leaf:
                    if tag != 6:
                        raise ValueError('Unexpected second incoming leg')
                    first_leaf = False
                    return 1
                return next(final[tag])

            trees.append((6, child(), child()))
            if next(tokens, None) is not None:
                raise ValueError('Extra prefix tokens')
    if len(set(trees)) != len(trees):
        raise ValueError('Duplicate labeled topology')
    return trees, physical


def fermion_sign(lines):
    endpoints = [end for _, end in sorted(lines)]
    inversions = sum(i > j for offset, i in enumerate(endpoints) for j in endpoints[offset+1:])
    return (-1)**inversions


def tree_rate(trees, physical, incoming_momenta, mass=1., charge=1./3., first=0, stop=None):
    """Sum coherent diagrams in each labeled spin state, then sum squared moduli."""
    n = len(physical)
    pin = np.array(incoming_momenta)
    future = pin.copy()
    future[2:] *= -1
    states = np.arange(first, (1 << n) if stop is None else stop)
    leaves = []
    for j, name in enumerate(physical):
        basis = (states >> j) & 1
        if name == 'A':
            leaves.append(('photon', polarizations(future[j])[basis], None, ()))
        else:
            electron = name == 'e'
            wf = spinors(future[j], electron, mass)
            column = (j < 2) == electron
            wave = wf if column else wf.conj() @ GAMMA0
            leaves.append(('column' if column else 'row', wave[basis], j, ()))

    @lru_cache(None)
    def momentum(node):
        if isinstance(node, int):
            return pin[node]
        return momentum(node[1]) + momentum(node[2])

    @lru_cache(None)
    def current(node, root=False):
        if isinstance(node, int):
            return leaves[node]
        tag, a, b = node
        left, right = current(a), current(b)
        if left[0] == 'photon' or (left[0], right[0]) == ('column', 'row'):
            left, right = right, left
        kind, wave, end, lines = left
        other, wave2, end2, lines2 = right
        joined = lines + lines2
        q = momentum(node)
        q2 = (q*METRIC) @ q
        if (kind, other) == ('row', 'column') and tag == 3:
            vector = np.einsum('si,mij,sj->sm', wave, GAMMA, wave2, optimize=True)
            return 'photon', vector / q2, None, joined + ((end2, end),)
        if other != 'photon' or kind not in ('row', 'column'):
            raise ValueError('Invalid QED vertex')
        if not root and tag != (6 if kind == 'row' else 7):
            raise ValueError('Fermion arrow inconsistent with CalcHEP tree')
        vertex = slash(wave2)
        if kind == 'row':
            value = np.einsum('si,sij->sj', wave, vertex)
            if not root:
                value = value @ (mass*IDENTITY-slash(q))/(q2-mass**2)
        else:
            value = np.einsum('sij,sj->si', vertex, wave)
            if not root:
                value = value @ (mass*IDENTITY+slash(q)).T/(q2-mass**2)
        return kind, value, end, joined

    amp = np.zeros(len(states), dtype=complex)
    for tree in trees:
        kind, last, end, lines = current(tree, True)
        if kind != 'row':
            raise ValueError('Root current must end at the incoming electron')
        amp += fermion_sign(lines + ((0, end),)) * np.einsum('si,si->s', last, leaves[0][1])
    photons = physical.count('A')
    pairs = (n-photons)//2
    normalization = 4 * factorial(photons) * factorial(pairs-1)**2
    rate = np.sum(abs(amp*charge**(n-2))**2)/normalization
    current.cache_clear()
    return float(rate)
