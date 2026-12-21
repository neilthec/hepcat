#!/usr/bin/env python3
"""Check the real-photon tree accompanying charged-lepton W-pair production."""
import argparse
import csv
from itertools import product
from math import fsum, isfinite, sqrt
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-fermion-pair-madloop'))
import closed

physical = closed.physical
POINTS = [(e, *angles) for e in (200., 500., 1000.)
          for angles in ((.19, .35, -.64, .7), (.79, -.71, .29, 2.2))]
SPINS = set(product((-1, 1), (-1, 1), (-2, 0, 2), (-2, 0, 2), (-2, 2)))


def generate(mg, ufo):
    physical.pair.four.prepare(mg.resolve(), ufo.resolve())
    model = Path('MG/models/loop_qcd_qed_sm')
    card = (model/'restrict_with_b_mass_no_widths.dat').read_text()
    values = dict(physical.inputs(), epsIR=1.234, epsUV=1.123)
    (model/'restrict_physical.dat').write_text(physical.set_card(card, values))
    physical.pair.generate('real', ['import model loop_qcd_qed_sm-physical',
                                    'generate e- e+ > w- w+ a'])


def compile_probe():
    folder, = Path('real/SubProcesses').glob('P*_*')
    src = (folder/'matrix.f').read_text()
    required = ('Process: e- e+ > w- w+ a', 'NCOLOR=1)', 'NCOMB=72)', 'NGRAPHS=28)',
                'MDL_ME', 'MDL_MH', 'MDL_MW', 'DATA IDEN/ 4/')
    if not all(k in src for k in required):
        raise ValueError('Unexpected real-emission process, multiplicity or normalization')
    # Only this additional Ward probe changes the photon polarization.
    # Entries 1 and 2 of the wavefunction retain the packed momentum.
    block = src[src.index('      SUBROUTINE GET_AMP('):src.index('      SUBROUTINE GET_JAMP(')]
    call = 'CALL VXXXXX(P(0,5),ZERO,NHEL(5),+1*IC(5),W(1,5))'
    if block.count(call) != 1:
        raise ValueError('Unexpected external photon wavefunction')
    ward = block.replace('GET_AMP(', 'WARD_AMP(').replace(call, call+'\n      W(3:6,5)=P(:,5)/P(0,5)')
    return physical.compile_probe('real', (HERE/'real.f').read_text()+'\n'+ward)


def obtain(beam, folder):
    raw = Path('real-'+beam+'.raw')
    if folder:
        values = closed.parameters(beam)
        del values['MU_R']
        card = Path('real/Cards/param_card.dat')
        card.write_text(physical.set_card(card.read_text(), values))
        run = subprocess.run(['./check'], cwd=folder, text=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT,
                             input=''.join(' '.join(map(str, p))+'\n' for p in POINTS))
        raw.write_text(run.stdout)
        run.check_returncode()
    return [line.split() for line in raw.read_text().splitlines()
            if line.startswith(('AVG', 'SPIN'))]


def write(beam, folder, averaged, helicity):
    lines = obtain(beam, folder)
    if len(lines) != len(POINTS)*73:
        raise ValueError('Missing real-emission data')
    peak_ward = peak_sum = 0.
    for i, point in enumerate(POINTS):
        marker, avg = lines[i*73]
        avg = float(avg)
        if marker != 'AVG' or not (isfinite(avg) and avg > 0.):
            raise ValueError('Invalid unpolarized result')
        spins = {}
        for marker, *h, value, ward in lines[i*73+1:i*73+73]:
            value, ward = float(value), float(ward)
            if marker != 'SPIN' or not all(isfinite(x) and x >= 0. for x in (value, ward)):
                raise ValueError('Invalid fixed-spin result')
            spins[tuple(map(int, h))] = value
            peak_ward = max(peak_ward, sqrt(ward/avg))
        if set(spins) != SPINS:
            raise ValueError('Invalid spin assignments')
        peak_sum = max(peak_sum, abs(fsum(spins.values())/4 - avg)/avg)
        averaged.writerow([beam, *point, avg])
        for h, value in sorted(spins.items()):
            helicity.writerow([beam, *point, *h, value])
    print(beam, 'normalized Ward amplitude', peak_ward, 'relative spin sum', peak_sum)
    if peak_ward > 1.e-10 or peak_sum > 1.e-12:
        raise ValueError('Failed real-emission Ward identity or spin sum')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse', action='store_true', help='reuse the generated tree')
    mode.add_argument('--replay', action='store_true', help='use the raw results')
    args = parser.parse_args()
    if not (args.reuse or args.replay):
        generate(args.mg, args.ufo)
    folder = None if args.replay else compile_probe()
    with open('averaged.csv', 'w') as avg, open('helicity.csv', 'w') as hel:
        averaged, helicity = [csv.writer(f, lineterminator='\n') for f in (avg, hel)]
        columns = 'beam energy r c z phi'.split()
        averaged.writerow(columns+['born'])
        helicity.writerow(columns+'h1 h2 h3 h4 h5 born'.split())
        for beam in ('e', 'm', 'l', 'x'):
            write(beam, folder, averaged, helicity)


if __name__ == '__main__':
    main()
