#!/usr/bin/env python3
"""Signed hh to hh in unitary gauge with two-component fermion products."""
import argparse
import csv
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import subprocess
import sys

import sympy as sp

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"charged-decay-reference"))
import charged as ch

ew,mp = ch.ew,ch.mp
mp.mp.dps = 55
H,v,C,Terms = ew.h,ew.vev,ew.C,ew.Terms
g3,g4 = -3*H/v,-3*H/v**2
zero = mp.mpf(0)
vectors = [(ew.w,2),(ew.z,1)]
matter = [(m*m,ch.colors[field]) for field,(m,_,_) in ch.species.items() if m]
grid = [(300,"-.3"),(500,".4"),(800,"-.27")]


def channels(E,x):
    s = mp.mpf(E)**2
    q = (4*H-s)/2
    return (s,q*(1-x),q*(1+x))


def prepare(executable):
    # The two orientations of the final state share scalar integrals.
    requests = []
    for a,_ in [*vectors,*matter,(H,1)]:
        for E,x in grid:
            S = channels(E,mp.mpf(x))
            requests.extend((3,a,s,zero) for s in S)
            requests.extend((4,a,s,t) for s,t in combinations(S,2))
    text = "".join(f"{n} {a} {H} {s} {t}\n" for n,a,s,t in requests)
    proc = subprocess.run([str(executable.resolve())],input=text,text=True,stdout=subprocess.PIPE,check=True)
    values = [mp.mpc(r,i) for name,r,i in (line.split() for line in proc.stdout.splitlines()
                                             if line.startswith("RESULT "))]
    if len(values)!=len(requests) or not all(map(mp.isfinite,values)):
        raise ArithmeticError("Missing scalar integral")
    integrals = dict(zip(requests,values))
    for (n,a,s,t),value in list(integrals.items()):
        if n==4:
            integrals[n,a,t,s] = value
    return integrals


def distance(n,H,s,t):
    # The triangle has external squares H,H,s. In a box all four
    # sides have square H and the two diagonals have squares s,t.
    d = [[0 if i==j else H for i in range(n)] for j in range(n)]
    if n==2:
        d[0][1] = d[1][0] = s
    else:
        d[0][2] = d[2][0] = s
        if n==4:
            d[1][3] = d[3][1] = t
    return d


@lru_cache(None)
def reductions(n,fermion):
    """Expand closed spin traces into powers of inverse denominators."""
    D = sp.symbols(f"d0:{n}")
    a,h,s,t = sp.symbols("a h s t")
    d = distance(n,h,s,t)
    def r(i,j):
        return (D[i]+D[j]+2*a-d[i][j])/2
    if fermion:
        # Sum both chiralities. Reflections remove the antisymmetric part.
        trace = a*a+a*sum(r(i,j) for i,j in combinations(range(n),2))
        trace += r(0,1)*r(2,3)-r(0,2)*r(1,3)+r(0,3)*r(1,2)
        trace *= 4
    else:
        # Choose the momentum part at a cyclic subset of the vertices.
        # The unbroken metric trace is continued separately below.
        trace = 4
        for rank in range(1,n+1):
            for subset in combinations(range(n),rank):
                trace += (-1/a)**rank*sp.prod(r(j,subset[i-1]) for i,j in enumerate(subset))
    powers,coeff = zip(*sp.Poly(trace,*D).terms())
    return powers,sp.lambdify((a,h,s,t),coeff,"mpmath")



def contraction_check():
    """Check the polynomial reductions against the original products at fixed momentum."""
    E,x = mp.mpf(250),mp.mpf(".4")
    p = mp.sqrt(E**2-H)
    k = mp.matrix([17,-9,11,7])
    r = [k,k+mp.matrix([E,0,0,p]),k+mp.matrix([2*E,0,0,0]),
         k+mp.matrix([E,-p*mp.sqrt(1-x*x),0,-p*x])]
    metric = mp.diag([1,-1,-1,-1])
    def norm(v):
        return (v.T*metric*v)[0]
    s,t = norm(r[0]-r[2]),norm(r[1]-r[3])

    def matrix(p,sign):
        E,x,y,z = p
        return mp.matrix([[E+sign*z,sign*(x-1j*y)],[sign*(x+1j*y),E-sign*z]])

    def trace(A):
        return sum(A[i,i] for i in range(A.rows))

    for fermion,shifts in ((False,r[::2]),(False,r[:3]),(False,r),(True,r)):
        n = len(shifts)
        a = ch.species["t"][0]**2 if fermion else ew.w
        if fermion:
            raw = 4*a*a
            for sign in (1,-1):
                for u,v in combinations(shifts,2):
                    raw += a*trace(matrix(u,sign)*matrix(v,-sign))
                line = mp.eye(2)
                for p in shifts:
                    line *= matrix(p,sign)
                    sign = -sign
                raw += trace(line)
        else:
            line = mp.eye(4)
            for p in shifts:
                line *= mp.eye(4)-p*p.T*metric/a
            raw = trace(line)
        powers,coeff = reductions(n,fermion)
        value = sum(c*mp.fprod((norm(p)-a)**k for k,p in zip(idx,shifts))
                    for idx,c in zip(powers,coeff(a,H,s,t)))
        if abs(raw-value)>mp.mpf("1e-40")*max(1,abs(raw)):
            raise ArithmeticError("Spin product mismatch")

class Integrals:
    def __init__(self,scale,table):
        self.mu = scale*ew.mz
        self.table = table

    def A(self,a):
        return a*Terms(1,0,1+mp.log(self.mu**2/a))

    @lru_cache(None)
    def B(self,a,s):
        beta = mp.sqrt(1-4*a/s)
        if s<0:
            log = 2*mp.atanh(1/beta)
        elif s<4*a:
            log = -2j*mp.atan(1/beta.imag)
        else:
            log = 2*mp.atanh(beta)-1j*mp.pi
        return Terms(1,0,2+mp.log(self.mu**2/a)-beta*log)

    def T(self,a,s):
        return self.table[3,a,s,zero]

    def D(self,a,s,t):
        return self.table[4,a,s,t]

    def cancel(self,a,d,idx,s,t):
        """Integrate a monomial after division by the full denominator."""
        keep = [i for i,k in enumerate(idx) if k==0]
        extra = [i for i,k in enumerate(idx) if k==2]
        if max(idx)>2 or len(extra)>2:
            raise ArithmeticError("Unexpected rank")
        n = len(keep)
        if n==0:
            return 0
        A = self.A(a)
        j = keep[0]
        if n==1:
            if len(extra)>1:
                raise ArithmeticError("Unexpected tadpole rank")
            return A if not extra else A*d[extra[0]][j]
        l = keep[1]
        p = d[j][l]
        B = self.B(a,p)
        if n==2:
            if not extra:
                return B
            i = extra[0]
            u = d[j][i]
            pu = (p+u-d[l][i])/2
            if len(extra)==1:
                return A+(u-pu)*B
            k = extra[1]
            v = d[j][k]
            pv = (p+v-d[l][k])/2
            uv = (u+v-d[i][k])/2
            # Integral of l_i l_j = g_ij B00 + p_i p_j B11.
            # Keep the finite term of 1/(D-1) times the UV pole.
            trace = A/2+(a-p/4)*B
            B00 = trace/3+2*trace.uv/9
            B11 = (A/2+p*B/4-B00)/p
            return (A*(p+u+v-2*(pu+pv))+B*(u*v-u*pv-v*pu)+4*(uv*B00+pu*pv*B11))
        if n==4:
            return self.D(a,s,t)
        k = keep[2]
        q,r = d[j][k],d[l][k]
        diagonal = next((x for x in (p,q,r) if x!=H),H)
        triangle = self.T(a,diagonal)
        if not extra:
            return triangle
        # In the surviving triangle the rank-one moment lies in the
        # span of the two independent shifts. Project the removed line.
        i, = extra
        u = d[j][i]
        pu,qu,pq = (p+u-d[i][l])/2,(q+u-d[i][k])/2,(p+q-r)/2
        det = p*q-pq*pq
        alpha,beta = (q*pu-pq*qu)/det,(p*qu-pq*pu)/det
        return ((1-alpha-beta)*self.B(a,r)+alpha*self.B(a,q)+beta*B+(u-alpha*p-beta*q)*triangle)

    @lru_cache(None)
    def trace(self,n,a,s,t=zero,fermion=False):
        powers,coeff = reductions(n,fermion)
        d = distance(n,H,s,t)
        result = Terms()
        for idx,c in zip(powers,coeff(a,H,s,t)):
            if c:
                result += c*self.cancel(a,d,idx,s,t)
        # D = 4-2 epsilon in the unbroken tensor trace. Only the
        # rank-zero bubble has a UV pole.
        if n==2:
            result -= 2
        return result


    @lru_cache(None)
    def two(self,s):
        # Conventional Higgs self-energy with the one-point term canceled.
        total = (g3*g3*self.B(H,s)-g4*self.A(H))/2
        for a,n in vectors:
            A = self.A(a)
            total += n*((2*a/v)**2*self.trace(2,a,s)+2*a/v**2*(3*A-2*a))/2
        for a,n in matter:
            total -= 2*n*a/v**2*(2*self.A(a)+(4*a-s)*self.B(a,s))
        return C*total

    @lru_cache(None)
    def three(self,s):
        total = -g3**3*self.T(H,s)+g3*g4*(2*self.B(H,H)+self.B(H,s))/2
        for a,n in vectors:
            tr = 2*self.trace(2,a,H)+self.trace(2,a,s)
            total += n*((2*a/v)**3*self.trace(3,a,s)+(2*a/v)**2/(2*v)*tr)
        for a,n in matter:
            trace = (4*a-H-s/2)*self.T(a,s)+2*self.B(a,H)+self.B(a,s)
            total -= 8*n*a*a/v**3*trace
        return C*total

    def four(self,channels):
        total = Terms()
        for s in channels:
            total += g4*g4*self.B(H,s)/2-2*g4*g3*g3*self.T(H,s)
            for a,n in vectors:
                total += n*(2*a/v**2)**2*(self.trace(2,a,s)/2+4*a*self.trace(3,a,s))
        for s,t in combinations(channels,2):
            total += g3**4*self.D(H,s,t)
            for a,n in vectors:
                total += n*(2*a/v)**4*self.trace(4,a,s,t)
            for a,n in matter:
                total -= 2*n*(a/v**2)**2*self.trace(4,a,s,t,True)
        return C*total


def shifts(I,scale):
    bosons = ew.Unitary(ew.mz,ew.mw,ew.mh,4*mp.pi/ew.e**2,I.mu).counterterms()
    pole,finite = ch.closed(scale,True),ch.closed(scale,False)
    def both(key):
        return bosons[key]+Terms(pole[key],0,finite[key])
    wave = both("dZ_HH")
    dv = both("dv_over_v")
    mass = I.two(H)
    dm = Terms(mass.uv,0,mass.finite.real)
    tad = -3*H*I.A(H)/2
    for a,n in vectors:
        tad -= n*a*(3*I.A(a)-2*a)
    for a,n in matter:
        tad += 4*n*a*I.A(a)
    relative = (dm+C*tad/v**2)/H
    return wave,dm,g3*(relative-dv+3*wave/2),g4*(relative-2*dv+2*wave)


def evaluate(I,ct,channels):
    wave,dm,cubic,quartic = ct
    tree = g4
    bare = I.four(channels)
    local = quartic
    for s in channels:
        d = s-H
        tree -= g3**2/d
        bare += -2*g3*I.three(s)/d+g3**2*I.two(s)/d**2
        local += -2*g3*cubic/d+g3**2*(d*wave-dm)/d**2
    return tree, bare, local


def generate(executable,output):
    contraction_check()
    integrals = prepare(executable)
    rows,previous,errors = [],{},[]
    for scale in (1,2):
        I = Integrals(scale,integrals)
        ct = shifts(I,scale)
        for sign in (1,-1):
            for E,z in grid:
                x = sign*mp.mpf(z)
                s = channels(E,x)
                tree,bare,local = evaluate(I,ct,s)
                loop = bare+local
                key = E,sign
                check = [abs(loop.uv),abs(loop.ir),abs(local.finite.imag),abs(bare.uv.imag)]
                if scale==2:
                    check.append(abs(loop.finite-previous[key]))
                if sign==-1:
                    check.append(abs(loop.finite-previous[E,1]))
                previous[key] = loop.finite
                errors.extend(check)
                print(E,x,scale,*[mp.nstr(y,17) for y in (tree,bare.uv,loop.finite,max(check))])
                rows.append([float(E),float(x),float(I.mu),tree,bare.uv.real,bare.finite.real,
                             bare.finite.imag,local.uv,local.finite.real,loop.uv.real,loop.finite.real,
                             loop.finite.imag])
    if not all(map(mp.isfinite,errors)) or max(errors)>mp.mpf("1e-30"):
        raise ArithmeticError("Failed on-shell projection "+str(max(errors)))
    print("Largest pole, phase, scale and interchange residual",mp.nstr(max(errors),7))
    with output.open("w") as stream:
        table = csv.writer(stream,lineterminator="\n")
        table.writerow("energy cosine mu born bare_pole bare_re bare_im ct_pole ct_re pole re im".split())
        for row in rows:
            table.writerow([str(x) if isinstance(x,float) else mp.nstr(x,22) for x in row])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--forward",action="store_true",help="approach forward and backward scattering")
    args = parser.parse_args()
    if args.forward:
        grid = [(300,".999999999"),(500,".9999999999"),(800,".99999999999")]
    generate(args.executable,args.output)
