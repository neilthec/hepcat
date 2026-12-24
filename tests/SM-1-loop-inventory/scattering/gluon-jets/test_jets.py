"""Controls for fixed-beam MadFKS external-gluon real processes."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import jet_native as jets


class Jets(unittest.TestCase):
    def test_partition(self):
        other = set(jets.ct.g_ct.CASES)
        current = set(jets.ct.CASES)
        self.assertEqual(len(current),90)
        self.assertFalse(current & other)
        self.assertEqual(current | other,{x for rows in jets.ct.ORDER['TASKS'] for x in rows})
        self.assertEqual(len(set(jets.ct.TASKS)),180)
        self.assertEqual(len(set(jets.Request(i).command for i in range(180))),180)
        for i,legs in enumerate(jets.ct.CASES):
            self.assertIn('G',legs[2:])
            qcd,ew = jets.Request(2*i),jets.Request(2*i+1)
            self.assertEqual((qcd.order,qcd.keep_born),('QCD',True))
            self.assertEqual((ew.order,ew.keep_born),('QED',False))
            self.assertEqual(qcd.sectors,3+int(legs[0]=='G'))
            self.assertEqual(ew.sectors,2+int(any(x.startswith('W') for x in legs)))
            self.assertEqual(qcd.vectors,2+int(legs[2:].count('G')==2 or 'A' in legs[2:]))
            self.assertNotIn('@',jets.cuts(legs))
            self.assertEqual(qcd.twins,legs[2]==legs[3])
            self.assertEqual(jets.ct.divisor(legs),{'G':96,'W+':18,'W-':18,'h':6,
                             'Z':18,'A':12}.get(legs[0],72 if qcd.twins else 36))
        with self.assertRaises(ValueError):
            jets.ct.variation(('G','u','A','u'),'QCD')

    def test_host_tags(self):
        req = jets.Request(72)
        data = dict(final_gluon=True,tag_pt_GeV=10,jet_radius=.4,provider='gluon_quark',
                    collinear_slicing=1e-6,soft_slicing=.001)
        self.assertEqual(req.verify_host(data)['collinear_slicing'],1e-6)
        for k,v in [('final_gluon',False),('tag_pt_GeV',0),('provider','gluon'),
                    ('jet_radius',.5),('collinear_slicing',.1),('soft_slicing',0)]:
            with self.assertRaises(ValueError):
                req.verify_host({**data,k:v})
            with self.assertRaises((ValueError,KeyError)):
                req.verify_host({n:z for n,z in data.items() if n!=k})

    def test_cuts(self):
        for legs,n,photons,tag in [
                (('W+','d','G','u'),2,0,True),
                (('G','t','G','t'),2,0,True),
                (('u','U','G','A'),1,1,False),
                (('u','U','G','G'),2,0,False)]:
            src = jets.cuts(legs)
            self.assertIn('nph.ne.'+str(photons),src)
            self.assertIn('nj.ne.'+str(n),src)
            self.assertIn('.neqv..'+str(tag).lower()+'.',src)
            with TemporaryDirectory() as d:
                folder = Path(d)
                f = folder/'SubProcesses/dummy_fct.f'
                f.parent.mkdir()
                f.write_text(src)
                jets.fks.check_measurement(folder,src)
                for old,new in [('0.4d0','0.5d0'),('10d0','20d0'),('0.64d0','0.7d0'),
                                ('q(0)**2.ge.','q(0)**2.le.'),('loc(iq).lt.1','loc(iq).lt.0')]:
                    with self.assertRaises(ValueError):
                        f.write_text(src.replace(old,new))
                        jets.fks.check_measurement(folder,src)


if __name__=='__main__':
    unittest.main()
