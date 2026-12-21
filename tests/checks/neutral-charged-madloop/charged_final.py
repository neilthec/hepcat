#!/usr/bin/env python3
"""Complete virtual corrections to neutral-boson scattering into charged pairs."""
import csv
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'neutrino-boson-madloop'))
import virtual
from scattering import arguments

PROCESSES = ('AA','hh','Ah','AZ','Zh','ZZ')
SLOTS = ('lepton','up','down')


def diagnostic():
    # Reuse the original generated loops for the pole choices.
    with open('top.csv','w') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow('process energy cosine mu h1 h2 h3 h4 raw_im linear_im complex_im physical_im'.split())
        for name in PROCESSES:
            raw,linear,full,primary = [virtual.combine(name,'up','t',None,scheme)
                                   for scheme in ('raw','linear','complex','physical')]
            for key,(rows,avg,status) in primary.items():
                order,E,c = key
                if order!='ew':
                    continue
                for spin,v in rows.items():
                    r = raw[key][0][spin]
                    a = linear[key][0][spin]
                    b = full[key][0][spin]
                    if r[:4]!=v[:4] or a[:4]!=v[:4] or b[:4]!=v[:4]:
                        raise ValueError('Inconsistent top scheme conversion')
                    w.writerow([name,E,c,virtual.physical.inputs()['MZ'],*spin,r[4],a[4],b[4],v[4]])


COUNTS = {
    'AAlepton': '2 Born, 224 loops, 22 R2, 0 UV',
    'AAup': '2 Born, 368 loops, 40 R2, 0 UV',
    'AAdown': '2 Born, 368 loops, 40 R2, 0 UV',
    'hhlepton': '3 Born, 381(+3) loops, 34 R2, 0 UV',
    'hhup': '3 Born, 540(+3) loops, 55 R2, 0 UV',
    'hhdown': '3 Born, 540(+3) loops, 55 R2, 0 UV',
    'Ahlepton': '2 Born, 251 loops, 33 R2, 0 UV',
    'Ahup': '2 Born, 395 loops, 51 R2, 0 UV',
    'Ahdown': '2 Born, 395 loops, 51 R2, 0 UV',
    'AZlepton': '2 Born, 256 loops, 22 R2, 0 UV',
    'AZup': '2 Born, 392 loops, 40 R2, 0 UV',
    'AZdown': '2 Born, 392 loops, 40 R2, 0 UV',
    'Zhlepton': '4 Born, 458(+2) loops, 79 R2, 0 UV',
    'Zhup': '4 Born, 618(+2) loops, 104 R2, 0 UV',
    'Zhdown': '4 Born, 618(+2) loops, 103 R2, 0 UV',
    'ZZlepton': '3 Born, 386(+5) loops, 34 R2, 0 UV',
    'ZZup': '3 Born, 525(+5) loops, 55 R2, 0 UV',
    'ZZdown': '3 Born, 525(+5) loops, 55 R2, 0 UV',
}


if __name__=='__main__':
    virtual.run(arguments(__doc__),SLOTS,PROCESSES,COUNTS)
    diagnostic()
