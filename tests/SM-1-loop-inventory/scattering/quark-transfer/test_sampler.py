"""Check the direct quark reference, physical color contractions and ordering."""
from itertools import product
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
from virtual import colors,ml,project,projected
from terms import dipoles,mp,qt


class QuarkSampler(unittest.TestCase):
    def test_project(self):
        seen=set()
        for i in range(len(ml.TASKS)):
            for a,b in ml.channels(i):
                seen.add((a,b))
                data=dict(provider='quark_pair',legs=[a,b,a,b],channel=a,real_gluon=True)
                self.assertEqual(project(data),i)
                for change in (dict(channel=a.swapcase()),dict(real_gluon=False),
                               dict(legs=[a,b,b.swapcase(),a.swapcase()])):
                    with self.assertRaises(ValueError):
                        project(dict(data,**change))
        self.assertEqual(len(seen),72)
        with self.assertRaises(ValueError):
            project(dict(provider='quark_pair',legs=['u','U','u','U'],channel='u',real_gluon=True))

    def test_correlators(self):
        # Test both orientations of the color matrix, the crossed W
        # current and the exchange of identical final-state fermions.
        E,z=500.,.4
        for a,b in (('u','c'),('u','C'),('T','b'),('d','d')):
            norm=0.
            for h in product((-1,1),repeat=4):
                s,o=(float(x.ew+x.gg) for x in projected(a,b,E,z,h))
                norm+=(9*s*s+2*o*o)/36
            c=colors(a,b,(E,z),norm)
            for i in ((0,1,2),(0,3,4),(1,3,5),(2,4,5)):
                self.assertAlmostEqual(math.fsum(c[j] for j in i)/norm,-4/3,places=13)
            m,n=[qt.external(f.lower())[0] for f in (a,b)]
            d=((E*E-m*m-n*n)**2-4*m*m*n*n)*(1-z)/(4*E*E)
            w=(E*E-m*m-n*n)/2
            def cusp(y,pair=False):
                t=mp.acosh(y)
                return (t-1j*mp.pi*pair)/mp.tanh(t)-1
            weight=(2*c[0]*cusp(w/(m*n),True)+c[1]*(cusp(1+d/(m*m))+cusp(1+d/(n*n)))
                    +2*c[2]*cusp((w-d)/(m*n)))
            expected=-complex(qt.g2*weight/(4*mp.pi**2))
            projections=dipoles(a,b,E,z)
            total=0j
            for h in product((-1,1),repeat=4):
                _,q,mixed,g=qt.project_poles(*projected(a,b,E,z,h),*projections)
                # The full projected pole combines pure EW and QCD dipoles.
                total+=q+mixed+g
            # Remove the EW soft component multiplying the strong Born.
            singlet=0.
            for h in product((-1,1),repeat=4):
                s,o=(float(x.ew) for x in projected(a,b,E,z,h))
                singlet+=(9*s*s+2*o*o)/36
            self.assertLess(abs(complex(total)/36-projections[0]*(norm-singlet)-expected)/norm,1.e-12)


if __name__=='__main__':
    unittest.main()
