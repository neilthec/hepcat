#!/usr/bin/env python3
"""Independent charged-lepton annihilation into all three neutrino flavors."""
import argparse
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'checks/exchange-pair-madloop'))
import exchange as probe

SLOTS = {'direct':'mu- mu+ > ve ve~','partners':'e- e+ > ve ve~'}

def generate(mg,ufo):
    probe.decays.prepare(mg.resolve(),ufo.resolve())
    for name, legs in SLOTS.items():
        probe.physical.pair.generate(name,['import model FullDecays-full',
            f'generate {legs} QED=2 QCD=0 [virt=QED]'])

def compare(name, reuse=False, replay=False):
    import csv
    from contextlib import ExitStack
    from itertools import product
    from math import log, isfinite
    counts = ('1 Born, 113(+2) loops, 28 R2, 0 UV' if name=='direct'
              else '3 Born, 263(+2) loops, 58 R2, 0 UV')
    if replay:
        folder = None
    elif reuse:
        folder, = Path(name,'SubProcesses').glob('P*_*')
    else:
        folder = probe.compile_probe(name,(SLOTS[name],counts))
    fields = 'beam field energy cosine mu '
    spins = 'h1 h2 h3 h4 '
    values = 'born ir_re ir_im re im'
    ct = 'bare_pole bare_re bare_im s_pole s_re t_pole t_re scalar_pole scalar_re'
    rows = 0
    worst = 0.
    with ExitStack() as stack:
        def writer(label,header):
            w=csv.writer(stack.enter_context(open(name+'-'+label+'.csv','w')),lineterminator='\n')
            w.writerow((fields+header).split())
            return w
        fixed, avg, terms = writer('helicity',spins+values),writer('averaged',values),writer('subtractions',spins+ct)
        for lepton,nu in product('eml',probe.BEAMS):
            if (nu=='n'+lepton)!=(name=='partners'):
                continue
            base = {}
            for scale in (1,2):
                data=probe.combine(name,folder,nu,lepton,scale,'shell',inverse=True)
                mu=probe.physical.inputs()['MU_R']*scale
                for point,table in data.items():
                    norm=table[()][0]
                    for h,row in table.items():
                        result=row[:5]
                        if scale==1:
                            base[point,h]=result
                        else:
                            b,p,q,r,s=base[point,h]
                            expected=(b,p,q,r+p*log(4),s+q*log(4))
                            worst=max(worst,max(abs(x-y) for x,y in zip(result,expected))/norm)
                        key=[lepton,nu,*point,mu,*h]
                        if h:
                            fixed.writerow(key+list(result))
                            shifts=list(row[5:])
                            if name=='direct':
                                shifts.extend([0.]*4)
                            if len(shifts)!=9:
                                raise ValueError('Missing local variation')
                            terms.writerow(key+shifts)
                            rows+=1
                        else:
                            avg.writerow(key+list(result))
            print(lepton,nu,rows,worst,flush=True)
    if rows!=(96 if name=='direct' else 48) or not isfinite(worst) or worst>1.e-10:
        raise ValueError('Incomplete grid or invalid scale variation')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mg',type=Path)
    p.add_argument('ufo',type=Path)
    p.add_argument('--generate-only',action='store_true')
    p.add_argument('--generated',action='store_true')
    p.add_argument('--reuse',action='store_true')
    p.add_argument('--replay',action='store_true')
    p.add_argument('--channel',choices=SLOTS)
    args=p.parse_args()
    if not (args.generated or args.reuse or args.replay):
        generate(args.mg,args.ufo)
    if not args.generate_only:
        for name in [args.channel] if args.channel else SLOTS:
            compare(name,args.reuse,args.replay)
