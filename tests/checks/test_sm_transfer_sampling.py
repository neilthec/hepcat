"""The transfer map must preserve both the cut and the angular integral."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
from sm_transfer_sampling import cosine, measure, pole


class TransferSampling(unittest.TestCase):
    @staticmethod
    def elastic(mass=0.):
        return dict(provider='neutral_transfer',energy_GeV=500.,abs_cos_max=.8,
                    legs=['ne' if mass==0 else 'e','M']*2,masses=[mass,.105]*2,
                    model={'mz':91.29214308315318})

    def test_inverse_and_jacobian(self):
        for mass in (0.,.0005):
            data=self.elastic(mass)
            d,c=pole(data),data['abs_cos_max']
            self.assertAlmostEqual(cosine(data,0.),-c,places=14)
            self.assertAlmostEqual(cosine(data,1.), c,places=14)
            for x in (.001,.1,.4,.5,.99):
                z=cosine(data,x)
                y,j=measure(data,z)
                self.assertAlmostEqual(y,x,places=14)
                derivative=(cosine(data,x+1.e-6)-cosine(data,x-1.e-6))/2.e-6
                self.assertAlmostEqual(j,derivative/(2*c),places=8)
                # Integrating the squared leading pole should be exact
                # at every sample, including near the forward edge.
                self.assertAlmostEqual(j/(d-z)**2,1/(d*d-c*c),places=13)

    def test_identical_symmetry(self):
        data=dict(self.elastic(.105),legs=['m']*4)
        d,c=pole(data),data['abs_cos_max']
        for x in (.001,.15,.3,.5,.7,.85,.999):
            z=cosine(data,x)
            self.assertAlmostEqual(cosine(data,1-x),-z,places=14)
            y,j=measure(data,z)
            self.assertAlmostEqual(y,x,places=14)
            self.assertAlmostEqual(j/(d-abs(z))**2,1/(d*(d-c)),places=13)

    def test_wrong_kinematics(self):
        data=self.elastic()
        for overrides in (dict(provider='pair_closed'),dict(abs_cos_max=1.),
                          dict(energy_GeV=.1),dict(legs=['ne','M','M','ne'])):
            with self.assertRaises(ValueError):
                pole(dict(data,**overrides))
        with self.assertRaises(ValueError):
            measure(data,1.)


if __name__=='__main__':
    unittest.main()
