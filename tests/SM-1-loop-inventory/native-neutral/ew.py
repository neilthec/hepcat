"""Independent on-shell counterterms for electroweak beams producing fermion or W pairs.

These routines belong to the MadLoop/MadFKS reference calculation only.
The local term acts before the native pole check. No HEPCAT amplitudes
or validation targets are used to generate the interference.
"""
from functools import lru_cache
import importlib.util
from pathlib import Path
import re

import mpmath as mp

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location(
    'massive_ew_export', HERE.parent / 'native-yukawa/ew.py')
_massive = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_massive)
independent_inputs = _massive.independent_inputs
precision_card = _massive.precision_card
prepare_ew = _massive.prepare_ew

BEAMS = ('AA', 'AZ', 'Ah', 'ZZ', 'Zh', 'hh')
LEPTONS = ('e', 'm', 'l')
QUARKS = ('u', 'd', 'c', 's', 't', 'b')
SPINS = {'A': (-1, 1), 'Z': (-1, 0, 1), 'h': (0,)}


@lru_cache(None)
def weak_module():
    # MG changes the working directory before creating each export.
    spec = importlib.util.spec_from_file_location('weak_variations', HERE/'ew_weak.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def scalar(x):
    # The Born contraction is real in the chosen scattering plane.
    # Imaginary field variations drop out of the real interference.
    return mp.nstr(mp.re(x), 30, strip_zeros=False) + '_16'


def line(name, x):
    if isinstance(x, tuple):
        return (f'      real*16, parameter :: {name}=(/\n'
                f'     & {scalar(x[0])},\n     & {scalar(x[1])} /)')
    return f'      real*16, parameter :: {name}=\n     & {scalar(x)}'


def routine(q, beam, order="QED"):
    """Emit the variation at arbitrary two-body momenta for the chosen fields."""
    if order not in ('QCD', 'QED') or order == 'QCD' and q.lower() not in QUARKS:
        raise ValueError('Expected QED, or QCD with an outgoing quark pair')
    sector = 'qcd' if order == 'QCD' else 'ew'
    if q == 'W+':
        return weak_module().pair_routine(beam, line)
    if beam.startswith('W'):
        return weak_module().routine(q, beam, line, sector)
    if (beam not in BEAMS and beam[::-1] not in BEAMS) or q not in QUARKS + LEPTONS:
        raise ValueError('Expected two neutral bosons and a massive charged pair')
    swap = beam not in BEAMS
    if swap:
        beam = beam[::-1]
    terms, _ = independent_inputs()
    m, charge, az, (zl, zr), dm, chi = terms.external_data(q, sector, 'physical')
    dz, dh, dt, dv, dg, base, extra, waveh, za = terms.varied_inputs(sector)
    ds = terms.constants()[1] if sector == 'ew' else terms.ZERO
    a, b = beam
    masses = {'A': 0, 'Z': terms.Z, 'h': terms.H}
    decl = [
        f'      integer, parameter :: lead={2 if swap else 1}',
        f'      integer, parameter :: colors={3 if q in QUARKS else 1}',
        f'      integer, parameter :: na={len(SPINS[a])},nb={len(SPINS[b])}',
    ]
    for name, x in dict(m=m, ma2=masses[a], mb2=masses[b], mz2=terms.Z,
                        mh2=terms.H, vev=terms.V, gweak=terms.g,
                        charge=charge, eq=terms.weak.e*charge,
                        qsw2=charge*terms.weak.sw**2).items():
        decl.append(line(name, x))
    decl.append(line('az(0:1)', tuple(az)))
    for name, x in dict(zl=zl, zr=zr, dm=dm, chi_m=chi, dh=dh, dt=dt, dv=dv,
                        waveh=waveh, za=za, dz=dz, ds=ds, base=base,
                        extra=extra, wavez=base-dg).items():
        decl.append(line(name+'(2)', (x.finite, x.uv+x.ir)))
    return (HERE/'ew-ct.f').read_text().replace('@INPUTS@', '\n'.join(decl))


def reference_gs():
    independent_inputs()
    from currents import GS
    return float(GS)


def match_strong(folder):
    # The standalone probe and MadFKS pole driver can use a different
    # g_s than the running one in MINT. Every counterterm here is
    # proportional to g_s^2, since the Born term is purely electroweak.
    path = folder/'SubProcesses/BinothLHA.f'
    call = '      call os_ew_shift(p,qes2,os_tree,os_ct)'
    text = path.read_text()
    if text.count(call) != 1 or '      alpha_S=g**2/(4d0*PI)' not in text:
        raise ValueError('Cannot identify the MadFKS strong coupling')
    path.write_text(text.replace(call, call+f'\n      os_ct=os_ct*(g/{reference_gs()}d0)**2'))


def configure_ew(folder, q, beam, order='QED', shift=None):
    """Match an export with one correction order and a pure EW Born term.

    A custom shift(field, beams) must emit os_ew_shift. For QCD, emit
    the variation at reference_gs() before the running coupling is applied.
    """
    if order not in ('QED', 'QCD'):
        raise ValueError('Expected QED or QCD')
    if shift is None:
        def shift(field, beams):
            return routine(field, beams, order)
    _massive.configure_ew(folder, q, beam, shift=shift)
    if order == 'QCD':
        match_strong(folder)
        configure_strong(folder)


def configure_strong(folder):
    # This model has no massless quarks. Require the native running
    # coupling to take the model-1 value at the reference scale.
    spec = importlib.util.spec_from_file_location('massive_qcd', HERE.parent/'native-top/run.py')
    mg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mg)
    alpha_s = mg.strong_input(folder)
    card = folder/'Cards/param_card.dat'
    text, count = re.subn(r'(?m)^([ \t]*\d+\s+)\S+(\s+# aS\b[^\n]*)',
                          lambda m: m[1]+f'{alpha_s:.16e}'+m[2], card.read_text())
    if count != 1:
        raise ValueError('Expected an independent strong coupling parameter')
    card.write_text(text)
