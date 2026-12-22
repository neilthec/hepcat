#!/usr/bin/env python3
"""Stratified MadLoop integration for the 30 massive gluon-quark channels.

The separate QCD single and double pole coefficients are required before
adding the MSbar beam term and the real gluon. This file does not compute
an NLO rate from a virtual projection alone.
"""
import math
from pathlib import Path
from itertools import combinations,product
import runpy
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
driver = runpy.run_path(str(HERE/'sm-boson-madloop-mc.py'))
sys.path.insert(0,str(HERE/'gluon-quark-madloop'))
import quarks as q
from operators import variation,color_correlations,ONE


def channels():
    for pair in q.PROCESSES:
        for slot in q.sectors(pair):
            for field in q.fields(pair,slot):
                yield pair,field,'gluon',slot,q.process_name(pair,slot)


def masses(pair,field):
    cfg = q.virtual.physical.inputs()
    if pair.startswith('W'):
        _,a,b,sign = q.channel(pair,field)
        fields = [a,b] if sign > 0 else [b,a]
    else:
        fields = [field,field]
    bosons = dict(A=0.,G=0.,h=cfg['MH'],Z=cfg['MZ'],W=cfg['MW'])
    return [bosons[pair[0]],bosons[pair[-1]],*(cfg[q.virtual.MASS[x]] for x in fields)]


PAIRS = list(combinations(range(4),2))


def colors(pair,field,energy,z,born):
    if pair != 'GG':
        beam = 1 if pair.startswith('W') else 0
        links = {(beam,2):-1.5*born,(beam,3):-1.5*born,(2,3):born/6}
    else:
        links = dict.fromkeys(PAIRS,0.)
        for spin in product(ONE['G'],ONE['G'],(-1,1),(-1,1)):
            coeff = variation(pair,field,energy,z,spin,'qcd')[0]
            for k,x in color_correlations(coeff).items():
                links[k] += float(x)/256
        for i,c in enumerate((3,3,4/3,4/3)):
            if abs(sum(v for k,v in links.items() if i in k) + c*born) > 1.e-8*born:
                raise ValueError("MadGraph tree or color average mismatch")
    return [links.get(k,0.) for k in PAIRS]


def averaged(case,points,reuse):
    pair,field,_,slot,name = case
    if reuse:
        folder, = Path(name,'SubProcesses').glob('P*_*')
        if not (folder/'check_dual_shell').is_file():
            raise ValueError('Missing compiled probe for '+name)
    else:
        q.export(pair,slot)
        folder = q.compile_probe(pair,slot,q.COUNTS[name])
    q.virtual.points = lambda _:points
    table = q.combine(pair,slot,field,folder)
    for energy,z in points:
        row = []
        for sector in ('ew','qcd'):
            spins,avg,checks = table[sector,energy,z]
            if not (spins and avg[0]>0 and all(map(math.isfinite,avg)) and
                    all(math.isfinite(x) and abs(x)<=1.e-9 for x in checks)):
                raise ValueError(f'Failed Born, Ward or pole check at {energy},{z}: {checks}')
            if sector=='ew':
                if abs(avg[1])>1.e-10*avg[0]:
                    raise ValueError('Unexpected EW double pole')
                row.extend((avg[0],avg[3],avg[5]))
            else:
                if not math.isclose(avg[0],row[0],rel_tol=1.e-10):
                    raise ValueError('Born projections differ between coupling orders')
                row.extend((avg[3],avg[5],avg[1]))
        yield row+colors(pair,field,energy,z,row[0])


if __name__ == '__main__':
    driver['main'](channels=channels,masses=masses,averaged=averaged,n=30,
                   columns=driver['COLUMNS']+['qcd_double']+
                   [f'color{i+1}{j+1}' for i,j in PAIRS], description=__doc__,
                   default_channel='GA',default_field='t')
