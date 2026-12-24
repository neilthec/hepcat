"""Replay a spin per original annihilation channel after factoring open lines."""
import csv
from pathlib import Path
import sys
import unittest

CHECKS=Path(__file__).resolve().parents[3]/'checks'
sys.path.insert(0,str(CHECKS/'gluon-quark-madloop'))
from operators import interference
from variation import variation
from pair_terms import amplitude


def representatives(directory,sector):
    selected={}
    with (CHECKS/directory/(sector+'-subtractions.csv')).open() as source:
        for row in csv.DictReader(source):
            key=(row['process'],row['field'])
            size=sum(abs(float(row[k])) for k in ('ct_pole','ct_re','phase'))
            if key not in selected or selected[key][0]<size:
                selected[key]=(size,row)
    for key,(size,row) in selected.items():
        h,k,a,b=(int(row['h'+str(i)]) for i in range(1,5))
        yield ((*key,float(row['energy']),float(row['cosine']),(h//2,k//2,a,b),sector),
               tuple(float(row[k]) for k in ('ct_pole','ct_re','phase')))


class Annihilation(unittest.TestCase):
    def test_local_terms(self):
        for sector in ('ew','qcd'):
            for folder,evaluate in (('neutral-charged-madloop',amplitude),
                                    ('charged-current-boson-madloop',variation),
                                    ('gluon-quark-madloop',interference)):
                checked=0
                for args,expected in representatives(folder,sector):
                    if evaluate is interference:
                        ct=evaluate(*args,'physical',0.)[2]
                    else:
                        b,d=evaluate(*args)
                        colors=3 if args[1].lower() in 'udcstb' else 1
                        ct=d*(2*colors*b)
                    p,c=complex(ct.uv+ct.ir),complex(ct.finite)
                    control=(p.real,c.real,c.imag)
                    self.assertLessEqual(max(abs(x-y) for x,y in zip(control,expected)),
                                         1.e-12*max(map(abs,expected)),args)
                    checked+=1
                self.assertGreater(checked,0)


if __name__=='__main__':
    unittest.main()
