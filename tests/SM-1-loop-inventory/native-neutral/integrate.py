#!/usr/bin/env python3
"""Independent, native fixed-order calculation for two neutral beams.

The user-facing HEPCAT projects run separately. No exported amplitude,
matrix element, phase-space sample or subtraction is read by this driver.
"""
import argparse
import importlib.util
from pathlib import Path
import re
import shutil
import sys

import ew
import ew_isr

HERE = Path(__file__).resolve().parent
YUKAWA = HERE.parent / 'native-yukawa'
sys.path.append(str(YUKAWA))
import native
from run import check

QUARKS = ew.QUARKS
BEAMS = ew.BEAMS
LEPTON = dict(e='e', m='mu', l='ta')
TASKS = [(beam + q, order) for beam in BEAMS for q in QUARKS + ew.LEPTONS
         for order in (('QCD', 'QED') if q in QUARKS else ('QED',))]


def fields(q, order):
    if q in LEPTON:
        if order != 'QED':
            raise ValueError('No QCD order for leptons')
        return LEPTON[q]+'- '+LEPTON[q]+'+'
    # At this order, with neither quark mixing nor closed quark traces,
    # only mass, Yukawa coupling and up/down quantum numbers are needed.
    f = q if order == 'QED' else ('t' if q in 'uct' else 'b')
    return f+' '+f+'~'


def process(case, order):
    return ' '.join(case[:2].lower())+' > '+fields(case[2], order)+' QED=2 QCD=0 ['+order+']'


def card_settings(folder, grid):
    path = folder/'Cards/run_card.dat'
    text = path.read_text()
    for key, value in dict(npoints_fo_grid=grid, ptl=0., etal=-1., etaj=-1.,
                           mll=0., mll_sf=0., drll=0., drll_sf=0.).items():
        text, n = re.subn(r'(?im)^[ \t]*[^!#=\n]+(=[ \t]*'+key+r'\b)',
                          lambda m: f' {value} '+m[1], text)
        check(n == 1, 'Missing fixed-order parameter '+key)
    path.write_text(text)


def select_ew(folder, include_born):
    card = folder/'Cards/FKS_params.dat'
    text = card.read_text()
    key = '#VetoedContributionTypes\n0\n-1'
    check(text.count(key) == 1, 'Unexpected contribution selection')
    if not include_born:
        text = text.replace(key, '#VetoedContributionTypes\n1\n2')
    key = '#VirtualFraction\n1.0d0'
    check(text.count(key) == 1, 'Unexpected virtual sampling')
    card.write_text(text.replace(key, '#VirtualFraction\n0.05d0'))


def prepare_phase_space(folder, exponent, emitters=2, incoming=False, *, multiplicity=1):
    native.massive_checks(folder)
    ew_isr.project_pair(folder)
    native.mg.stable_replay(folder)
    native.mg.resolve_dead_cone(folder, exponent)
    ew_isr.stable_soft(folder)
    native.stable_recoil(folder)
    native.angular_map(folder)
    if emitters:
        native.stable_radiation(folder, emitters=emitters, incoming=incoming, multiplicity=multiplicity)
    spec = importlib.util.spec_from_file_location('soft_test', YUKAWA/'soft-check.py')
    soft = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(soft)
    path = folder/'SubProcesses/test_soft_col_limits.f'
    check(not path.is_symlink(), 'Require private soft test source')
    path.write_text(soft.corrected(path.read_text()))


def check_measurement(folder, cut):
    # MG rewrites fixed-form Fortran with different indentation and case.
    # A run card mentioning the file is insufficient. Verify the code.
    def normalized(text):
        # MG wraps long comments into extra C lines. Ignore only comment
        # cards in column one, never continuations or executable lines.
        code = '\n'.join(line for line in text.splitlines()
                        if not line.startswith(('C','c','*','!')))
        return ''.join(code.lower().split())
    linked = (folder/'SubProcesses/dummy_fct.f').read_text()
    signature = 'logicalfunctiondummy_cuts('
    check(normalized(linked).count(signature) == 1 and
          normalized(cut) in normalized(linked), 'MadFKS did not link the requested cuts')


def sampling_settings(order, points=None, grid=None):
    """Numerical defaults for independent MadFKS runs with a separate QCD correction."""
    strong = order == 'QCD'
    if points is None:
        points = 262144 if strong else 32768
    if grid is None:
        grid = 8192 if strong else 2048
    return points, grid


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--list', action='store_true')
    parser.add_argument('--index', type=int, choices=range(len(TASKS)))
    parser.add_argument('--mg', type=Path)
    parser.add_argument('--ufo', type=Path)
    parser.add_argument('--work', type=Path)
    parser.add_argument('--seed', type=int)
    parser.add_argument('--grid', type=int)
    parser.add_argument('--points', type=int)
    parser.add_argument('--exponent', type=int, choices=(12, 13, 14), default=13)
    args = parser.parse_args()
    if args.list:
        for i, (case, order) in enumerate(TASKS):
            print(i, case, order, process(case, order), sep='\t')
        return
    if args.index is None or not args.work or not args.mg or not args.ufo:
        parser.error('Supply --index, --work, --mg and --ufo')
    case, order = TASKS[args.index]
    beam, q = case[:2], case[2]
    strong = order == 'QCD'
    samples, grid = sampling_settings(order, args.points, args.grid)
    seed = args.seed if args.seed is not None else 240101 + args.index
    if min(samples, grid, seed) <= 0:
        parser.error('All sampling settings must be positive')
    folder = Path('ref'+case)
    ufo = args.ufo.resolve(strict=True)
    cut = (HERE/'veto.f').read_text()
    check(cut.startswith('      logical function dummy_cuts('), 'Use column 7 for fixed-form cuts')
    root = native.prepare(args.mg.resolve(strict=True), args.work.resolve())
    model = 'loop_sm'
    if not strong:
        check(not (root/'models/loop_qcd_qed_sm').is_symlink(), 'Use a private model')
        shutil.copytree(ufo, root/'models/loop_qcd_qed_sm', dirs_exist_ok=True,
                        ignore=shutil.ignore_patterns('__pycache__','*.pyc','*.pkl'))
        model = ew.prepare_ew(root)
    native.export(folder, process(case, order), model)
    if strong:
        ew.precision_card(folder)
        native.qcd_settings(folder, q, fields(q, order)[0], None, seed, samples)
    else:
        native.mg.integration_settings(folder, seed, samples)
        ew.configure_ew(folder, q, beam)
        select_ew(folder, include_born=q in LEPTON)
    card_settings(folder, grid)
    shutil.copyfile(HERE/'veto.f', folder/'Cards/tagged.f')
    prepare_phase_space(folder, args.exponent)
    check(native.mg.integrate(folder), 'Native integration failed')
    check_measurement(folder, cut)
    print(next((folder/'Events').glob('run_*/res_1.txt')).read_text(), flush=True)


if __name__ == '__main__':
    main()
