"""Coverage and kinematics checks for direct scattering references."""
from itertools import chain
import math
from pathlib import Path
import sys
import unittest

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent/'compton-fks')]
from compton_channels import channels
from terms import variations,frame,contract
from verify import TASKS,fields,spins
import runpy
project=runpy.run_path(str(HERE/'virtual.py'))['project']


class Compton(unittest.TestCase):
    def test_physical_coverage(self):
        requests=list(chain.from_iterable(fields(i) for i in range(len(TASKS))))
        cases={(p[0],f,p[1],f) for p,f in requests}
        self.assertEqual(len(requests),162)
        self.assertEqual(len(cases),162)
        self.assertEqual(cases,set(channels()))
        self.assertEqual(sum(len(spins(p)) for p,f in requests),2592)

    def test_public_project(self):
        for i in range(len(TASKS)):
            for p,f in fields(i):
                data=dict(provider='boson_transfer',channel='_'.join(p),
                          legs=(p[0],f,p[1],f),real_gluon=f.lower() not in 'eml')
                self.assertEqual(project(data),i)
                for change in (dict(channel=p),dict(real_gluon=not data['real_gluon']),
                               dict(legs=(p[0],f,p[1],f.swapcase()))):
                    with self.assertRaises(ValueError):
                        project(dict(data,**change))

    def test_direct_spacelike_and_scale(self):
        for process,field in (('AA','u'),('AZ','E'),('hA','t'),('Zh','L'),('hh','B')):
            h=spins(process)[0]
            current,*rest=frame(process,field,500,.4,h)
            self.assertLess(contract(current,current),0.)
            tree,local,poles=variations(process,field,500,.4,h)
            value,next_scale,expected=variations(process,field,500,.4,h,2)
            self.assertGreater(tree,0.)
            self.assertEqual(tree,value)
            self.assertEqual(poles,expected)
            self.assertGreater(poles[0],0.)
            self.assertEqual(poles[1]>0,field.lower() not in 'eml')
            for (p,a),(q,b) in zip(local,next_scale):
                self.assertEqual(p,q)
                self.assertLess(abs(b-a-p*math.log(4)),1.e-12*max(tree,abs(a)))


if __name__=='__main__':
    unittest.main()
