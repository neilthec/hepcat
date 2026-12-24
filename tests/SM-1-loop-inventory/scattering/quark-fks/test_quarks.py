"""Native elastic quark channels, orientation and normalization."""
import itertools
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from rates import TASKS,Request
from spacelike import routine,terms
from paired import TASKS as PAIRED


class Transfer(unittest.TestCase):
    def test_channels(self):
        pairs = {(a,b) for i,x in enumerate(('ud','cs','tb'))
                 for y in ('ud','cs','tb')[i+1:] for a,b in itertools.product(x,y)}
        self.assertEqual(len(TASKS),48)
        self.assertEqual(len(set(TASKS)),48)
        self.assertEqual({(a.lower(),b.lower()) for a,b,_,_ in TASKS},pairs)
        for i,legs in enumerate(TASKS):
            self.assertEqual(legs[:2],legs[2:])
            r = Request(i)
            self.assertEqual(r.legs,legs)
            self.assertEqual((r.order,r.sectors,r.factor),('QED QCD',8,1))
        self.assertEqual(len(set(TASKS+PAIRED)),72)
        self.assertEqual(sum(x==y for x,y,_,_ in PAIRED),12)
        for i,legs in enumerate(PAIRED):
            r = Request(i,PAIRED)
            self.assertEqual(r.legs,legs)
            self.assertEqual(r.sectors,6 if legs[0]==legs[1] else 8)
        for bad in ('uDdU','ddDD','uUuU','uctb'):
            with self.assertRaises(ValueError):
                routine(bad)

    @unittest.skipUnless(shutil.which('gfortran'),'Requires gfortran')
    def test_massive_gluon_exchange(self):
        # Isolate the g_s^4 tree coefficient from three couplings. For partners
        # or identical quarks the mixed term need not vanish.
        program = """      program probe
      implicit none
      real*8 p(0:3,4),a,b,q,z,bs,b0,b2,d(2,0:3)
      integer i
      a=(500d0**2+@MA@**2-@MB@**2)/1000d0
      b=500d0-a
      q=sqrt(a**2-@MA@**2)
      p(:,1)=(/a,0d0,0d0,q/)
      p(:,2)=(/b,0d0,0d0,-q/)
      do i=-3,3
       z=i/4d0
       p(:,3)=(/a,q*sqrt(1d0-z*z),0d0,q*z/)
       p(:,4)=p(:,1)+p(:,2)-p(:,3)
       call four_shift(p,8100d0,0d0,b0,d)
       call four_shift(p,8100d0,1d0,bs,d)
       call four_shift(p,8100d0,2d0,b2,d)
       print *,z,(b2-4*bs+3*b0)/12
      enddo
      end
"""
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch)
            for legs in TASKS[32:36]+PAIRED[16:18]+PAIRED[4:6]:
                ma,mb = [float(terms.external(x.lower())[0]) for x in legs[:2]]
                src = routine(legs)
                if legs[0]==legs[1]:
                    # Exact massless identity as an isolated regression only.
                    ma = mb = 0.
                    src = re.sub(r'(?m)^(      m\([1-4]\)=).*$',r'\g<1>0',src)
                main = program.replace('@MA@',str(ma)+'d0').replace('@MB@',str(mb)+'d0')
                text = main+src.replace('*16','*8').replace('_16','_8')
                (path/'probe.f').write_text(text)
                subprocess.run(['gfortran','-ffixed-line-length-none','probe.f','-o','probe'],
                               cwd=path,check=True)
                values = subprocess.check_output([path/'probe'],text=True)
                self.assertEqual(len(values.splitlines()),7)
                s,m2 = 500**2,ma**2+mb**2
                for row in values.splitlines():
                    z,r = map(float,row.split())
                    t = -(s-(ma+mb)**2)*(s-(ma-mb)**2)*(1-z)/(2*s)
                    u = 2*m2-s-t
                    born = 4/9*((s-m2)**2+(u-m2)**2+2*t*m2)/t**2
                    if legs[0]==legs[1]:
                        born += 4/9*((s*s+t*t)/(u*u)-2*s*s/(3*u*t))
                        born /= 2
                    self.assertAlmostEqual(r/born,1,places=12)


if __name__=='__main__':
    unittest.main()
