"""Independent two-body weak cuts using physical MadGraph helicity states."""
import argparse
import csv
import ctypes
from itertools import product
from math import pi, sqrt
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'ew-charged-pair-madloop'))
import physical

BEAMS = {'e': 'e- e+', 'b': 'b b~', 'm': 'mu- mu+'}
STATES = {'ww': 'w+ w-', 'zz': 'z z', 'zh': 'z h', 'hh': 'h h',
          'wg': 'w+ g-', 'gw': 'g+ w-', 'gg': 'g+ g-', 'zx': 'z g0',
          'xx': 'g0 g0', 'xh': 'g0 h'}
PROCESSES = {beam+state: f'{pair} > {bosons}'
             for beam, pair in BEAMS.items() for state, bosons in STATES.items()}
PROCESSES.update({'eb': 'e- e+ > b b~', 'em': 'e- e+ > mu- mu+'})


def export(mg, ufo):
    physical.pair.four.prepare(mg.resolve(), ufo.resolve())
    model = Path('MG/models/loop_qcd_qed_sm')
    card = (model / 'restrict_with_b_mass_no_widths.dat').read_text()
    (model / 'restrict_physical.dat').write_text(physical.set_card(
        card, dict(physical.inputs(), epsIR=1.234, epsUV=1.123)))
    commands = ['import model loop_qcd_qed_sm-physical']
    for n, process in enumerate(PROCESSES.values()):
        commands.append(('add process' if n else 'generate') + f' {process} @{n}')
    physical.pair.generate('tree', commands)


def subroutine(key, idx):
    """Keep MG-generated fermion exchange. Include the full Born for interference."""
    folder, = Path('tree/SubProcesses').glob(f'P{idx}_*')
    source = (folder/'matrix.f').read_text()
    amp = source.split('      SUBROUTINE GET_AMP(')[1].split('\n      END\n')[0]
    diagrams = [line for line in amp.splitlines() if 'CALL ' in line]
    selected = []
    n = 0
    # Four external particles. Each graph then has a current and an amplitude.
    # A current with W(1,2) attaches both incoming particles, an s channel.
    if (len(diagrams) - 4) % 2:
        raise ValueError('Incomplete HELAS call sequence')
    for left, right in zip(diagrams[4::2], diagrams[5::2]):
        if 'W(1,5)' not in left or 'AMP(' not in right:
            raise ValueError('Unexpected HELAS calls for '+key)
        if key in ('eb', 'em') or 'W(1,2)' not in left:
            n += 1
            selected.extend([left, re.sub(r'AMP\(\d+\)', f'AMP({n})', right)])
    expected = 1 if key[1:] in ('ww', 'wg', 'gw', 'gg') else 2
    if n != (4 if key in ('eb', 'em') else expected):
        raise ValueError('Unexpected diagram count for '+key)
    # Include a fourth vector wave function k/M for the covariant comparator.
    # Physical polarizations retain MG's original VXXXXX calls and phases.
    external = []
    for line in diagrams[:4]:
        external.append(line)
        if ' VXXXXX' in line:
            leg, mass = re.search(r'P\(0,(.)\),(MDL_M.),NHEL', line).groups()
            external.append(f'      IF(NHEL({leg}).EQ.4) W(3:6,{leg})=P(0:3,{leg})/{mass}')
    return f"""
      SUBROUTINE TREES{key}(NP,NC,PALL,HEL,OUT)
      IMPLICIT NONE
      INTEGER NP,NC,I,J,IC(4),NHEL(4),HEL(4,NC)
      REAL*8 PALL(0:3,4,NP), P(0:3,4), ZERO
      PARAMETER (ZERO=0D0)
      COMPLEX*16 W(20,5), AMP({n}),OUT(NC,NP)
      INCLUDE 'coupl.inc'
      IC=1
      DO I=1,NP
      P=PALL(:,:,I)
      DO J=1,NC
      NHEL=HEL(:,J)
{chr(10).join(external+selected)}
      OUT(J,I)=SUM(AMP)
      ENDDO
      ENDDO
      END
"""


def build():
    values = physical.inputs()
    del values['MU_R']
    card = physical.set_card(Path('tree/Cards/param_card.dat').read_text(), values)
    if any(float(line.split()[2]) for line in card.splitlines() if line.startswith('DECAY ')):
        raise ValueError('Expected zero widths')
    Path('tree/Cards/param_card.dat').write_text(card)
    src = """
      SUBROUTINE INITCUT()
      CALL SETPARA('param_card.dat')
      END
"""
    src += ''.join(subroutine(key, idx) for idx, key in enumerate(PROCESSES))
    Path('cuts.f').write_text(src)
    with Path('tree.build').open('w') as log:
        subprocess.run(['make', '-C', 'tree/SubProcesses/P0_emep_wpwm', '-j1', 'check'],
                       check=True, stdout=log, stderr=subprocess.STDOUT)
    subprocess.run(['gfortran', '-O2', '-ffixed-line-length-132', '-fPIC', '-shared',
                    '-Itree/SubProcesses', 'cuts.f', '-Ltree/lib', '-ldhelas', '-lmodel',
                    '-o', 'trees.so'], check=True)


def trees(lib, key, a, b, states):
    p = np.empty((len(b), 4, 4))
    p[:, :2], p[:, 2:] = a, b
    hel = np.array([(*h, *k) for h in product((-1, 1), repeat=2) for k in states], dtype=np.int32)
    out = np.empty((len(b), 4, len(states)), dtype=np.complex128)
    routine = getattr(lib, 'trees'+key+'_')
    routine.restype = None
    routine(ctypes.byref(ctypes.c_int(len(b))), ctypes.byref(ctypes.c_int(len(hel))),
            *(ctypes.c_void_p(x.ctypes.data) for x in (p, hel, out)))
    return out


def pair(energy, m, n, direction):
    q0 = (energy**2+m*m-n*n)/(2*energy)
    q = sqrt(q0*q0-m*m)
    momenta = np.empty((len(direction), 2, 4))
    momenta[:, 0, 0], momenta[:, 1, 0] = q0, energy-q0
    momenta[:, 0, 1:], momenta[:, 1, 1:] = q*direction, -q*direction
    return q, momenta


def angles(axis, n):
    # Resolve the sharp peaks in each hemisphere with a logarithmic map.
    r, w = np.polynomial.legendre.leggauss(n)
    scale = np.log1p(10000.)
    x = np.expm1(scale*(r+1)/2)/10000.
    dx = w*scale/2*(.0001+x)
    z = np.r_[1-x, x-1]
    phi = np.arange(2*n)*pi/n
    x = np.outer(np.sqrt(1-z*z), np.cos(phi))
    y = np.outer(np.sqrt(1-z*z), np.sin(phi))
    z = np.broadcast_to(z[:, None], x.shape)
    c, s = axis[2], axis[0]
    v = np.stack((c*x+s*z, y, c*z-s*x), axis=2).reshape(-1, 3)
    return v, np.repeat(np.r_[dx, dx], 2*n)/(4*n)


def sample(lib, energy, z, flavor, n):
    a = physical.inputs()
    masses = dict(w=a['MW'], g=a['MW'], z=a['MZ'], x=a['MZ'], h=a['MH'])
    axes = np.array([[0., 0., 1.], [sqrt(1-z*z), 0., z]])
    m = np.array([a['Me'], a['MB'] if flavor == 'b' else a['MM']])
    nc = 3 if flavor == 'b' else 1
    k, beams = zip(*(pair(energy, mi, mi, d[None, :]) for mi, d in zip(m, axes)))
    born = trees(lib, 'e'+flavor, *beams, list(product((-1, 1), repeat=2)))[0]
    born2 = np.sum(abs(born)**2)*nc/4
    result = {}
    angular_grids = [angles(axis, n) for axis in axes]
    for state in STATES:
        m1, m2 = map(masses.get, state)
        states = list(product(*[(-1, 0, 1, 4) if p in 'wz' else (0, ) for p in state]))
        weights = np.array([(-1.)**s.count(4) for s in states])
        both = np.zeros(2)
        physical_spin = np.array([4 not in spin for spin in states])
        for i, (v, grid_weights) in enumerate(angular_grids):
            q, outgoing = pair(energy, m1, m2, v)
            exchanged = np.array([0., a['MT'] if flavor == 'b' else 0.]) if state[0] in 'wg' else m
            # D_i is proportional to the product of the t and u denominators.
            # The complementary weight cancels the sharp pole along the other axis.
            beta = 2*q*np.array(k)/((energy**2-m1*m1-m2*m2)/2+exchanged**2-m**2)
            d = 1-(beta*(v@axes.T))**2
            w = grid_weights*(d[:, 1-i]/d.sum(axis=1))
            left = trees(lib, 'e'+state, beams[0], outgoing, states)
            right = trees(lib, flavor+state, beams[1], outgoing, states)
            base = np.einsum('niq,njq,ij,n->q', left, right.conj(), born.conj(), w).real
            both += [(base*physical_spin).sum(), base @ weights]
        result[state] = both*nc/4*(2*q/energy)/(8*pi)/(2 if state in ('zz', 'hh', 'xx') else 1)

    sectors = [('charged', ['ww'], ['wg', 'gw', 'gg']),
               ('neutral', ['zz', 'zh', 'hh'], ['zx', 'xx', 'xh'])]
    for name, physical_states, extra in sectors:
        full = sum(result[s][0] for s in physical_states)
        proj = sum(result[s][1] for s in physical_states+extra)
        with (HERE.parent/'ew-weak-box-madloop/imaginary.csv').open() as f:
            rows = [r for r in csv.DictReader(f) if r['sector'] == name and r['channel'] == 'e'+flavor
                    and float(r['energy']) == energy and float(r['costheta']) == z]
        native = sum(float(r['imaginary']) for r in rows)/4
        born_ref = sum(float(r['born']) for r in rows)/4
        if len(rows) != 16 or not np.isclose(born2, born_ref, rtol=1.e-12, atol=0):
            raise ValueError('MadLoop Born or spin count mismatch')
        if not np.isclose(proj, native, rtol=0, atol=2.e-12*born_ref):
            raise ValueError('MadLoop cut mismatch')
        yield [name, 'e'+flavor, energy, z, born2, full, native, full-native, proj]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate', nargs=2, metavar=('MG', 'UFO'), type=Path)
    args = parser.parse_args()
    if args.generate:
        export(*args.generate)
    build()
    lib = ctypes.CDLL('./trees.so')
    cwd = Path.cwd()
    try:
        os.chdir('tree/SubProcesses/P0_emep_wpwm')
        lib.initcut_.restype = None
        lib.initcut_()
    finally:
        os.chdir(cwd)
    results = []
    for energy, z in [(500., .3), (750., .79)]:
        for flavor in ('b', 'm'):
            low = list(sample(lib, energy, z, flavor, 40))
            high = list(sample(lib, energy, z, flavor, 58))
            for a, b in zip(low, high):
                if a[:5] != b[:5] or not np.allclose(a[5:], b[5:], rtol=0, atol=2.e-12*b[4]):
                    raise ValueError('Unstable angular integral')
                print(*b[:4], 'grid change / Born', abs(a[5]-b[5])/b[4],
                      'covariant cut vs MadLoop / Born', abs(b[-1]-b[6])/b[4], flush=True)
                results.append(b[:8])
    with Path('cut.csv').open('w') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow('sector channel energy costheta born full_imaginary '
                     'projected_imaginary lower_imaginary'.split())
        out.writerows(results)


if __name__ == '__main__':
    main()
