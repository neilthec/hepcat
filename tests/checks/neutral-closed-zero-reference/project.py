#!/usr/bin/env python3
"""Exact independent Feynman projections for Zhh and ZZZ on their complex mass shells."""
from itertools import permutations, product
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'neutral-decay-zero-reference'))
from zeros import (R, I, t, x, y, z, m, u, w, left, right, vec, dot, matrix,
                   adj, metric, projector, cubic, quartic, test)


def shell(scalars):
    """In units M_Z/2. The two h mass squares are 1+w, with w arbitrary."""
    a, b = (I*(1+w)/2, (1-w)/2) if scalars else (2*I, R.one)
    momenta = vec(2,0,0,0), vec(-1,a,b,0), vec(-1,-a,-b,0)
    squares = tuple(dot(p,p) for p in momenta)
    test(squares == ((R(4),1+w,1+w) if scalars else (R(4),)*3), 'masses')
    test(not any(sum(momenta)), 'momentum conservation')
    bases = []
    for j,p in enumerate(momenta):
        if j and scalars:
            bases.append([None])
            continue
        basis = [vec(p[1]/p[0],1,0,0), vec(p[2]/p[0],0,1,0), vec(0,0,0,1)]
        test(not any(dot(p,v) for v in basis), 'spin basis')
        bases.append(basis)
    orders = [(0,1,2),(0,2,1)] if scalars else list(permutations(range(3)))
    return momenta, list(product(*bases)), orders


def epsilon(a,b,c,d):
    """Alternating spinor trace. Its overall scale drops out."""
    A,B,C,D = map(matrix,(a,b,c,d))
    return np.trace(A @ adj(B) @ C @ adj(D) - A @ adj(D) @ C @ adj(B))


def covariants(P,S):
    """Overcomplete scalar coefficients after Feynman tensor integration."""
    if S[1] is None:
        return [dot(S[0],p) for p in P]
    z = [[dot(e,p) for p in P] for e in S]
    terms = [a*b*c for a,b,c in product(*z)]
    terms.extend(epsilon(*S,p) for p in P)
    for i in range(3):
        a,b = S[(i+1)%3],S[(i+2)%3]
        terms.extend(dot(a,b)*x for x in z[i])
        for j in range(3):
            e = epsilon(a,b,P[(j+1)%3],P[(j+2)%3])
            terms.extend(e*x for x in z[i])
    return terms


def triangle(P,S):
    """One orientation, with the loop shifted by the two Feynman parameters."""
    ell = vec(t,x,y,z)
    k = ell+P[0]*left-P[2]*right
    links = k-P[0],k+P[2],k
    delta = m*m+dot(ell,ell)-sum(weight*dot(link,link) for weight,link in
                                 zip((left,right,1-left-right),links))
    test(all(not delta.diff(v) for v in (t,x,y,z)), 'loop shift')
    one = np.diag(vec(1,1))
    masses = one*(m+I*u), one*(m-I*u)
    momentum = [(adj(matrix(p)),matrix(p)) for p in links]
    vertex = [(one,one) if e is None else (matrix(e),adj(matrix(e))) for e in S]
    polynomials = [R.zero for i in range(4)]
    for side in product((0,1),repeat=3):
        # Count right-handed vector couplings, leaving the ratio arbitrary.
        index = sum(h for h,v in zip(side,S) if v is not None)
        chain = one
        for i,h in enumerate(side):
            out = h ^ int(S[i] is None)
            link = momentum[i][out] if out == side[(i+1)%3] else masses[out]
            chain = chain @ vertex[i][h] @ link
        polynomials[index] += np.trace(chain)
    return delta, polynomials


def radial(poly):
    """Rank <= 3. Keep 1, the four-dimensional spin trace and u^2 separately."""
    test(all(sum(power[:5]) <= 3 for power in poly), 'tensor rank')
    origin = [(a,R.zero) for a in (t,x,y,z,u)]
    def pair(a):
        return poly.diff(a).diff(a).compose(origin)
    return poly.compose(origin), pair(t)-pair(x)-pair(y)-pair(z), pair(u)


def charged_vectors(scalars):
    """Check W triangle and contact reversal before integration."""
    momenta, states, _ = shell(scalars)
    for dim in (5,6):
        def extend(a):
            # Reserve w for the W projector, using 'left' for the h mass ratio.
            return vec(*(v.compose(w,left) for v in a), *([0]*(dim-4)))

        k = vec(t,x,y,z,u,*([0]*(dim-5)))
        P = list(map(extend,momenta))
        links = k-P[0],k+P[2],k
        for i in range(3):
            a,b = links[i-1],links[i]
            test(not any(a-b-P[i]),'W routing')
            test(np.array_equal(projector(b),projector(-b).T),'W link reversal')
            if i and scalars:
                g = metric(dim)
                test(np.array_equal(g,g.T),'hWW reversal')
            else:
                for e in {tuple(s[i]) for s in states}:
                    X = extend(e)
                    test(np.array_equal(cubic(a,-b,X),-cubic(-b,a,X).T),'ZWW reversal')
        for _,e,f in states:
            if scalars:
                contact = metric(dim)
                reverse = metric(dim)
            else:
                contact = quartic(extend(e),extend(f))
                reverse = quartic(extend(f),extend(e))
            test(np.array_equal(contact,reverse.T),'W contact reversal')


def check(scalars):
    charged_vectors(scalars)
    momenta, states, orders = shell(scalars)
    name = 'Zhh' if scalars else 'ZZZ'
    raw, projected, exposed = 0,0,0
    for state in states:
        basis, traces, delta = [],[],[]
        for order in orders:
            P = [momenta[i] for i in order]
            S = [state[i] for i in order]
            basis.append(covariants(P,S))
            d, coefficients = triangle(P,S)
            delta.append(d)
            traces.append(coefficients)
        test(all(d == delta[0] for d in delta),name+' Feynman denominators')
        raw += sum(bool(v) for v in basis[0])
        test(not any(map(sum,zip(*basis))), name+' Bose projection')
        for group in zip(*traces):
            if any(group):
                exposed += 1
            if any(radial(group[0])):
                projected += 1
            test(not any(radial(sum(group))),name+' angular projection')
    test(raw and exposed and projected,name+' missing nonzero intermediate terms')
    print(name,len(states),'polarizations,',len(basis[0]),'covariants,',raw,
          'nonzero slots before Bose sum,',projected,
          'nonzero fermion projections before the sum. All final coefficients vanish.')


if __name__ == '__main__':
    check(True)
    check(False)
