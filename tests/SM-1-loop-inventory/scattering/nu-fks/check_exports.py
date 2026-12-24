"""Exercise each public host request used in the scattering batches without integrating."""
import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

SECTORS = {'':96, 'partners':12, 'charged':84, 'identical':6, 'quarks':48, 'paired':24,
           'weak':120, 'compton':162, 'compton-w':192, 'gluon':48, 'final-gluon':90,
           'lepton-pair':36}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build',required=True,type=Path)
    parser.add_argument('--scratch',type=Path)
    a=parser.parse_args()
    tool=Path(__file__).with_name('hosts.py')
    seen=set()
    failures=[]
    for sector, size in SECTORS.items():
        flag=['--'+sector] if sector else []
        for i in range(size):
            with TemporaryDirectory(dir=a.scratch) as tmp:
                cmd=[sys.executable, '-B', tool, *flag, '--index', str(i), '--build', a.build,
                     '--project', Path(tmp)/'project', '--export-only']
                p=subprocess.run(cmd,capture_output=True,text=True,timeout=180)
                if p.returncode:
                    failures.append((sector,i))
                    print('FAILED',sector,i,p.stderr[-900:],file=sys.stderr,flush=True)
                    continue
                line,=[x for x in p.stdout.splitlines() if x.startswith('EXPORT_ONLY ')]
                _, index, b1, b2, arrow, c1, c2=line.split()
                pair=(tuple(sorted((b1,b2))),tuple(sorted((c1,c2))))
                if int(index)!=i or arrow!='->' or pair in seen:
                    raise ValueError('Repeated or mislabeled reaction '+line)
                seen.add(pair)
                print(sector or 'neutrino',line,flush=True)
    if failures or len(seen)!=918:
        raise SystemExit('Check incomplete '+repr(failures))
    print('918 distinct exports checked. No point or integral was tested.')


if __name__=='__main__':
    main()
