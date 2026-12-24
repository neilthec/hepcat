"""Controls for fixed-beam MadFKS external-gluon real processes."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import shutil
import subprocess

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
        heavy = jets.Request(24)
        with self.assertRaises(ValueError):
            heavy.verify_host(data)
        with self.assertRaises(ValueError):
            heavy.verify_host({**data,'minimum_transfer_GeV':0})
        self.assertEqual(heavy.verify_host({**data,'minimum_transfer_GeV':10})['minimum_transfer_GeV'],10)
        self.assertIn('sum(q(1:3)**2)-100d0',jets.cuts(heavy.legs))
        self.assertNotIn('-100d0',jets.cuts(req.legs))
        for k,v in [('final_gluon',False),('tag_pt_GeV',0),('provider','gluon'),
                    ('jet_radius',.5),('collinear_slicing',.1),('soft_slicing',0)]:
            with self.assertRaises(ValueError):
                req.verify_host({**data,k:v})
            with self.assertRaises((ValueError,KeyError)):
                req.verify_host({n:z for n,z in data.items() if n!=k})

    @unittest.skipUnless(shutil.which('gfortran'),'Requires gfortran')
    def test_unclustered_transfer_cut(self):
        # Two exactly collinear constituents make the central tagged
        # jet. The beam-to-quark transfer must be evaluated before the
        # merge. Test the timelike, near-spacelike and accepted regions.
        probe = """      program check
      implicit none
      logical dummy_cuts
      integer s(5),f(5)
      real*8 p(0:4,5),m2,q2,e,k,d,l,u,t
      s=(/-1,-1,1,1,1/)
      f=(/23,2,21,2,21/)
      m2=91d0**2
      q2=.00216d0**2
      e=(500d0**2+m2-q2)/1000d0
      k=sqrt(e**2-m2)
      p=0d0
      p(0,1)=e
      p(3,1)=k
      p(0,2)=500d0-e
      p(3,2)=-k
      p(4,1)=sqrt(m2)
      p(4,2)=sqrt(q2)
      p(4,4)=sqrt(q2)
      do
         read(*,*,end=10)t
         d=(m2+q2-t)/(2*e)
         l=sqrt(d*d-q2)
         u=(500d0-d-l)/2
         p(0,3)=u+l
         p(1,3)=-u-l
         p(0,4)=d
         p(1,4)=l
         p(0,5)=u
         p(1,5)=u
         print *,dummy_cuts(p,s,f)
      enddo
 10   end

      subroutine amcatnlo_fastjetppgenkt_timed(p,np,r,pt,a,j,n,m)
      implicit none
      integer np,n,m(5)
      real*8 p(0:3,5),j(0:3,5),r,pt,a
      if(np.ne.3.or.pt.ne.10d0.or.r.ne.0.4d0.or.a.ne.-1d0)
     $    error stop
      n=2
      j(:,1)=p(:,1)
      j(:,2)=p(:,2)+p(:,3)
      m(1:3)=(/1,2,2/)
      end
"""
        with TemporaryDirectory() as td:
            root = Path(td)
            (root/'nexternal.inc').write_text('      integer,parameter :: nexternal=5\n')
            (root/'probe.f').write_text(probe+jets.cuts(('Z','u','G','u')))
            subprocess.run(['gfortran','-fcheck=all','probe.f','-o','probe'],cwd=root,check=True)
            result = subprocess.check_output(['./probe'],cwd=root,text=True,
                                             input='50\n-50\n-101\n-1000\n')
            self.assertEqual(result.split(),['F','F','T','T'])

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
