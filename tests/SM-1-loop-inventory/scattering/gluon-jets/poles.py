"""Check pole cancellation in every observed-gluon channel, without a survey."""
import argparse
import subprocess
from pathlib import Path
from jet_channels import channels


def probe(legs):
    a,b,c,d=legs
    if a.lower() not in tuple('udcsbt'):
        return ['jet-transfer',a+'_'+c,b]
    if c in ('W+','W-'):
        return ['jet-annihilation',('W-' if c=='W+' else 'W+')+d,a.swapcase()]
    return ['jet-annihilation',c+d,a]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('build',type=Path,help='Build directory for these two probes')
    p.add_argument('models',type=Path)
    args=p.parse_args()
    failed=[]
    rows=list(channels())
    if len(set(rows))!=90 or len(rows)!=90:
        raise ValueError('Incomplete physical gluon inventory')
    for i,legs in enumerate(rows):
        name,pair,field=probe(legs)
        result=subprocess.run([args.build/name,args.models,pair,field,*legs])
        if result.returncode:
            failed.append((i,legs))
    if failed:
        raise RuntimeError(f'Failed gluon pole checks {failed}')
    print('90 reactions at two angles passed the QCD infrared pole checks.')


if __name__=='__main__':
    main()
