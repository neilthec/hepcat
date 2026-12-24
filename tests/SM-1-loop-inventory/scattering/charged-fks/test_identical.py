"""Two crossed graphs interfere before the single final-state divisor."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import identical
from elastic_rate import Request


class Identical(unittest.TestCase):
    def test_fermion_statistics(self):
        self.assertEqual(len(identical.TASKS),6)
        for i,field in enumerate("eEmMlL"):
            r = Request(i,identical.TASKS,identical.variation,identical.denominator)
            self.assertEqual(r.legs,(field,)*4)
            self.assertEqual((r.emitters,r.sectors),(4,3))
            self.assertEqual(r.factor,1)
        with self.assertRaises(ValueError):
            identical.variation("e","E","QED")

    @unittest.skipUnless(shutil.which("gfortran"),"Requires gfortran")
    def test_identical_photon(self):
        # In the massless QED limit the spin-averaged result becomes
        # e^4[(s^2+u^2)/t^2 + (s^2+t^2)/u^2 + 2s^2/(ut)] after 1/2!.
        decl = """      real*16,parameter::ma=0,mb=0,qa=-1,qb=-1,
     & mz2=3,mh2=4,vev=1,gz2=0,e2=1,az(2)=0,bz(2)=0,
     & la(2)=0,ra(2)=0,lb(2)=0,rb(2)=0,common(2)=0,
     & de(2)=(/0.125_16,0._16/),ds2(2)=0,dz(2)=0,dh(2)=0,
     & dt(2)=0,pref(2)=0
"""
        main = """      program probe
      implicit none
      real*8 p(0:3,4),bt,ct(2),z
      integer i
      p(:,1)=(/1d0,0d0,0d0,1d0/)
      p(:,2)=(/1d0,0d0,0d0,-1d0/)
      do i=-3,3
       z=i/4d0
       p(:,3)=(/1d0,sqrt(1d0-z*z),0d0,z/)
       p(:,4)=p(:,1)+p(:,2)-p(:,3)
       call os_ew_shift(p,3d0,bt,ct)
       print *,z,bt,ct
      enddo
      end
"""
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch)
            for f,sign in [('l',1),('L',-1)]:
                src = identical.variation(f,f,'QED')
                start = src.index('      integer, parameter :: sa=')
                end = src.index('      r=real(p(:,1)',start)
                src = src[:start]+decl+f'      integer,parameter::sa={sign},sb={sign}\n'+src[end:]
                text = main+src.replace('*16','*8').replace('_16','_8')
                (path/'probe.f').write_text(text)
                subprocess.run(['gfortran','-ffixed-line-length-none','probe.f','-o','probe'],
                               cwd=path,check=True)
                values = subprocess.check_output([path/'probe'],text=True)
                self.assertEqual(len(values.splitlines()),7)
                for row in values.splitlines():
                    z,bt,finite,pole = map(float,row.split())
                    s,t,u = 4,-2*(1-z),-2*(1+z)
                    born = (s*s+u*u)/(t*t)+(s*s+t*t)/(u*u)+2*s*s/(u*t)
                    self.assertAlmostEqual(bt/born,1,places=12)
                    self.assertAlmostEqual(finite/born,.5,places=12)
                    self.assertEqual(pole,0.)


if __name__=='__main__':
    unittest.main()
