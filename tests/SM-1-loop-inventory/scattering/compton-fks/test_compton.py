"""Check Compton enumeration, hard photon counting and the native audit."""
from collections import Counter
from pathlib import Path
import math
import shutil
import subprocess
import tempfile
import unittest

from compton import CASES, TASKS, Request, cuts, fks, variation


class Compton(unittest.TestCase):
    def test_inventory(self):
        self.assertEqual(len(CASES),162)
        self.assertEqual(len(set(CASES)),162)
        self.assertEqual(Counter(order for legs,order in TASKS),{'QED':162,'QCD':108})
        for i,(legs,order) in enumerate(TASKS):
            a,x,b,y = legs
            self.assertEqual(x,y)
            self.assertIn(a,'AZh')
            self.assertIn(b,'AZh')
            req = Request(i)
            self.assertEqual((req.sectors,req.factor),(2,1))
            self.assertEqual(req.vectors,2 if b=='A' else 1)
            self.assertIn('nph.ne.'+str(int(b=='A')),cuts(legs))

    def test_linked_cut(self):
        cut = cuts(('A','e','A','e'))
        with tempfile.TemporaryDirectory() as scratch:
            folder = Path(scratch)
            sub = folder/'SubProcesses'
            sub.mkdir()
            path = sub/'dummy_fct.f'
            wrapped = cut.replace('the radiation veto.', 'the radiation\nC      veto.')
            path.write_text(wrapped)
            fks.check_measurement(folder,cut)
            for old,new in [('0.02d0','0.03d0'),('0.64d0','0.65d0'),
                            ('nph.ne.1','nph.ne.0'),('v(3)**2','v(1)**2'),
                            ('     $    (sum','C    $    (sum')]:
                with self.subTest(value=new),self.assertRaises(ValueError):
                    path.write_text(wrapped.replace(old,new))
                    fks.check_measurement(folder,cut)


    @unittest.skipUnless(shutil.which('gfortran'),'Requires gfortran')
    def test_klein_nishina(self):
        # Unpolarized Born per initial color. Cross a fermion and its
        # antiparticle, and exercise both native daughter orderings.
        main = """      program probe
      implicit none
      real*8 p(0:3,4),bt,d(2)
      read(*,*)p
      call os_ew_shift(p,8100d0,bt,d)
      print *,bt
      end
"""
        terms,_ = fks.ew.independent_inputs()
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch)
            for f,first in [('e',3),('E',4),('t',4),('T',3)]:
                m,charge = map(float,terms.external_data(f.lower(),'ew','physical')[:2])
                source = variation(('A',f,'A',f),'QED',first)
                (path/'probe.f').write_text(main+source)
                subprocess.run(['gfortran','probe.f','-o','probe'],cwd=path,check=True)
                energy,z = 500.,-.31
                k = (energy**2-m**2)/(2*energy)
                x = k*math.sqrt(1-z*z)
                p = [[k,0,0,k],[energy-k,0,0,-k],
                     [k,x,0,k*z],[energy-k,-x,0,-k*z]]
                if first==4:
                    p[2],p[3] = p[3],p[2]
                line = ' '.join(str(x) for leg in p for x in leg)+'\n'
                actual = float(subprocess.check_output([path/'probe'],text=True,input=line))
                a,b = k*energy,k*(energy-k+k*z)
                diff = m*m*(1/b-1/a)
                expected = 2*(charge*float(terms.weak.e))**4*(a/b+b/a-2*diff+diff**2)
                self.assertAlmostEqual(actual/expected,1,places=12)

    @unittest.skipUnless(shutil.which('gfortran'),'Requires gfortran')
    def test_photon_assignment(self):
        main = """      program probe
      implicit none
      integer s(5),pdg(5),i
      real*8 p(0:4,5)
      logical dummy_cuts
      s=(/-1,-1,1,1,1/)
      pdg=(/22,11,22,11,22/)
      p=0
      p(0,1:2)=250
      p(3,1)=250
      p(3,2)=-250
      p(0,4)=250
      p(1,4)=-250
      do i=5,11,6
       p(0,3)=250-i
       p(0,5)=i
       p(1,3)=p(0,3)
       p(1,5)=p(0,5)
       print *,dummy_cuts(p,s,pdg)
       print *,dummy_cuts(p(:,(/1,2,5,4,3/)),s,pdg)
      enddo
      end
"""
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch)
            (path/'nexternal.inc').write_text('      integer,parameter::nexternal=5\n')
            (path/'probe.f').write_text(main+cuts(CASES[0]))
            subprocess.run(['gfortran','probe.f','-o','probe'],cwd=path,check=True)
            self.assertEqual(subprocess.check_output([path/'probe'],text=True).split(),
                             ['T','T','F','F'])


if __name__=='__main__':
    unittest.main()
