"""Local counterterms for private MadFKS four-quark exports.

Use the independent massive tree and variations of quark_terms.py.
Trace their real arithmetic once, with invariant masses and external
spinors left symbolic. There are no tabulated values of the weight.
"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/'checks/quark-pair-madloop'))
import quark_terms as terms
from quark_terms import mp, Tree, Terms

GENERATIONS = ('ud','cs','tb')


def channels():
    for i,a in enumerate(GENERATIONS):
        for b in GENERATIONS[i+1:]:
            for q in a:
                for r in b:
                    yield 'neutral', q, r
    for q in 'udcstb':
        yield 'elastic', q, q
    for q,r in GENERATIONS:
        yield 'partners', q, r
    for a in GENERATIONS:
        for b in GENERATIONS:
            if a != b:
                yield 'charged', a[0], b[0]


def conjugates():
    for a in GENERATIONS:
        for b in GENERATIONS:
            if a != b:
                yield 'charged', a[1], b[1]


def number(x):
    # At first order only the real part of the shift interferes with
    # the planar tree. There are no products of two local variations.
    z = mp.nstr(mp.re(x), 30, strip_zeros=False)
    if '.' not in z and 'e' not in z:
        z += '.0'
    return '('+z+'_16)'


class Program:
    def __init__(self):
        self.values = {}

    def ref(self, value):
        if isinstance(value, Expression):
            if value.owner is not self:
                raise ValueError('Expression belongs to another program')
            return value.ref
        return self.save(number(value)).ref

    def save(self, expr):
        index = self.values.setdefault(expr, len(self.values)+1)
        return Expression(self, f'v({index})')


class Expression:
    def __init__(self, program, ref):
        self.owner, self.ref = program, ref

    def emit(self, op, a, b):
        if isinstance(a, Terms) or isinstance(b, Terms):
            return NotImplemented
        return self.owner.save(self.owner.ref(a)+op+self.owner.ref(b))

    def __add__(self, b): return self.emit('+', self, b)
    def __sub__(self, b): return self.emit('-', self, b)
    def __mul__(self, b): return self.emit('*', self, b)
    def __truediv__(self, b): return self.emit('/', self, b)
    def __rsub__(self, b): return self.emit('-', b, self)
    def __rtruediv__(self, b): return self.emit('/', b, self)
    def __neg__(self): return self.emit('-', 0, self)
    __radd__ = __add__
    __rmul__ = __mul__


def routine(group, beam, field):
    allowed = set(channels())
    allowed.update(conjugates())
    if (group,beam,field) not in allowed and (group,field,beam) not in allowed:
        raise ValueError('Unknown four-quark order')
    program = Program()
    labels = terms.state(beam, field, group)
    s, t = [Expression(program,k) for k in ('s','t')]
    a,b,x,y = [[[Expression(program,f'w({k},{j},{i})') for k in (1,2)]
                for j in (1,2)] for i in range(1,5)]
    singlet, octet = Tree(), Tree()
    direct = (terms.charged(labels, s, b,a,x,y) if group=='charged'
              else terms.neutral(beam, field, s, b,a,x,y))
    singlet.add(direct,1,0)
    octet.add(direct,0,1)
    if group in ('elastic','partners'):
        cross = (terms.neutral(beam, beam, t, x,a,b,y) if group=='elastic'
                 else terms.charged((beam,field,beam,field), t, x,a,b,y))
        singlet.add(cross,-terms.THIRD,-4*terms.THIRD**2)
        octet.add(cross,-2,terms.THIRD)
    return emit_shift(program,labels,singlet,octet)


def emit_shift(program, labels, singlet, octet):
    born = [0]*3
    delta = [Terms() for _ in range(4)]
    extra = [0]*4
    for k, tree in zip((9,2),(singlet,octet)):
        for i,u in enumerate((tree.ew,tree.gg)):
            for j,v in enumerate((tree.ew,tree.gg)):
                born[i+j] += k*u*v
            for j,v in enumerate((tree.dEW,tree.dQonE+tree.dEonQ,tree.dGG)):
                delta[i+j] += v*(2*k*u)
            extra[i+2] += 2*k*u*tree.rational
    # EWR2-massive uses actual flavor names, without permuting slots.
    missing = sum(terms.external(q)[0]**2 for q in 'udcs')
    outputs = []
    for i,born_term in enumerate(born):
        outputs.append(f'        b({i})=b({i})+{program.ref(born_term)}')
    for i,ct in enumerate(delta):
        pole = ct.uv+ct.ir
        if i >= 2:
            pole -= (i-1)*terms.BETA*born[i-1]
        finite = ct.finite + extra[i]*missing + (ct.uv+ct.ir)*Expression(program,'logmu')
        for j,c in enumerate((finite,pole),1):
            outputs.append(f'        d({j},{i})=d({j},{i})+{program.ref(c)}')
    ops = [f'        v({i})='+expr for expr,i in program.values.items()]
    masses = [f'      m({i})='+number(terms.external(q)[0]) for i,q in enumerate(labels,1)]
    masses.append('      gr='+number(terms.GS))
    masses.append('      mz2='+number(terms.weak.mz**2))
    return (HERE/'four-quarks.f').read_text().replace('@SIZE@',str(len(ops))).replace(
        '@PARAMETERS@','\n'.join(masses)).replace('@COEFFICIENTS@','\n'.join(ops+outputs))
