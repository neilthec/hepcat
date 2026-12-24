"""Regression for the external reference's massive FKS recoil boost."""
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from integrate import native

SOURCE = """      program test
      implicit none
      real*8 shat,sqrtshat,xmj2,xmrec2,xmhat,xmjhat
      real*8 cffC2,expybst,sumrec
      integer status
      do
      read(*,*,iostat=status) sqrtshat,xmj2,xmrec2,sumrec
      if(status.lt.0)exit
      if(status.ne.0)error stop
      shat=sqrtshat**2
      xmhat=sqrt(xmrec2)/sqrtshat
      xmjhat=sqrt(xmj2)/sqrtshat
      cffC2=(1-(xmhat-xmjhat)**2)*(1-(xmhat+xmjhat)**2)
      if(xmrec2.lt.1.d-16*shat)then
         expybst=sqrtshat*sumrec/(shat-xmj2)*
     &           (1+xmj2*xmrec2/(shat-xmj2)**2)
      else
         expybst=sumrec/(2*sqrtshat*xmrec2)*
     &           (shat+xmrec2-xmj2-shat*sqrt(cffC2))
      endif
      write(*,*)expybst
      enddo
      end
"""


class Recoil(unittest.TestCase):
    @unittest.skipUnless(shutil.which('gfortran'),'Needs gfortran')
    def test_boost(self):
        # Zero energy radiation leaves the spectator momentum unchanged.
        # Include a known small spectator cancellation and finite boosts.
        rows,expected = [],[]
        for m,r in [(.0005,.00216),(.00216,.0005),(1.,0.),(80.385,125.),(173.,4.18)]:
            energy = (500**2+r*r-m*m)/1000
            p = math.sqrt((energy+r)*(energy-r))
            for scale in (.68,1.):
                rows.append(f'500 {m*m} {r*r} {(energy+p)*scale}')
                expected.append(scale)
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            sub = root/'SubProcesses'
            sub.mkdir()
            src = sub/'genps_fks.f'
            src.write_text(SOURCE)
            def error():
                subprocess.run(['gfortran','genps_fks.f','-o','probe'],cwd=sub,check=True)
                values = subprocess.check_output([sub/'probe'],text=True,input='\n'.join(rows)+'\n')
                nums = list(map(float,values.split()))
                self.assertEqual(len(nums),len(expected))
                return max(abs(x-y) for x,y in zip(nums,expected))
            self.assertGreater(error(),1.e-7)
            native.stable_recoil(root)
            self.assertLess(error(),1.e-14)
            with self.assertRaises(ValueError):
                native.stable_recoil(root)


if __name__=='__main__':
    unittest.main()
