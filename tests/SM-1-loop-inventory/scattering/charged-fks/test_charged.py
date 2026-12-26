"""Regress the distinct charged-beam catalog and independent local interference."""
from collections import Counter
from itertools import product
from pathlib import Path
import math
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import elastic_rate as driver


class ChargedElastic(unittest.TestCase):
    def test_native_sampling_follows_order_and_respects_overrides(self):
        def settings(index,*extra):
            argv=['elastic_rate.py','--index',str(index),'--mg','mg','--ufo','model',
                  '--work','work',*extra]
            with patch.object(sys,'argv',argv), patch.object(driver,'run') as run:
                driver.execute(driver.TASKS,driver.channels,driver.shift,driver.denominator,100,'Test')
                args,req=run.call_args.args
                return req.order,args.points,args.grid,args.seed
        qcd=next(i for i,(_,order) in enumerate(driver.TASKS) if order=='QCD')
        qed=next(i for i,(legs,order) in enumerate(driver.TASKS)
                 if order=='QED' and legs==driver.TASKS[qcd][0])
        self.assertEqual(settings(qcd),('QCD',262144,8192,100+qcd))
        self.assertEqual(settings(qed),('QED',32768,2048,100+qed))
        self.assertEqual(settings(qcd,'--points','109','--seed','53'),('QCD',109,8192,53))
        self.assertEqual(settings(qed,'--grid','1024'),('QED',32768,1024,100+qed))
        with patch.object(sys,'stderr'), self.assertRaises(SystemExit):
            settings(qcd,'--grid','0')

    def test_orders_and_species(self):
        reqs = [driver.Request(i) for i in range(len(driver.TASKS))]
        self.assertEqual(len(reqs),156)
        self.assertEqual(Counter(q.order for q in reqs),Counter(QED=84,QCD=72))
        self.assertEqual(Counter(q.name for q in reqs if q.keep_born),
                         Counter({q.name:1 for q in reqs}))
        self.assertEqual([q.legs for q in reqs if q.keep_born],list(driver.channels()))
        for q in reqs:
            a,b,c,d = q.legs
            self.assertEqual((a,b),(c,d))
            self.assertNotEqual(a.lower(),b.lower())
            self.assertEqual(q.factor,1)
            self.assertEqual(q.sectors,4 if q.order=='QED' else 2)
            self.assertEqual(q.command,driver.fks.command(q.legs,q.order))

    def test_charge_flow(self):
        for f,order in [('m','QED'),('t','QED'),('u','QCD')]:
            for a,b in product(('e','E'),(f,f.upper())):
                source = driver.shift(a,b,order)
                self.assertIn('sa='+('1' if a=='e' else '-1'),source)
                self.assertIn('sb='+('1' if b==f else '-1'),source)
                self.assertNotIn('@',source)
        for args in [('e','E','QED'),('m','l','QCD'),('ne','m','QED')]:
            with self.assertRaises(ValueError):
                driver.shift(*args)

    @unittest.skipUnless(shutil.which("gfortran"),"Requires gfortran")
    def test_unequal_mass_photon(self):
        # For this isolated vector-current check binary64 is sufficient.
        # Production uses binary128. Test all four charge assignments.
        decl = """      real*16,parameter::ma=3,mb=5,qa=-1,qb=1,
     & mz2=3,mh2=4,vev=1.e20_16,gz2=0,e2=1,az(2)=0,bz(2)=0,
     & la(2)=0,ra(2)=0,lb(2)=0,rb(2)=0,common(2)=0,
     & de(2)=(/0.125_16,0._16/),ds2(2)=0,dz(2)=0,dh(2)=0,
     & dt(2)=0,pref(2)=0
"""
        main = """      program probe
      implicit none
      real*8 p(0:3,4),bt,ct(2)
      integer i
      p=0
      do i=1,3
       read(*,*)p(:,1),p(:,2),p(:,3)
       p(:,4)=p(:,1)+p(:,2)-p(:,3)
"""
        calls = []
        routines = []
        for i,(a,b) in enumerate(product((-1,1),repeat=2)):
            label = 'check'+str(i)
            calls.append(f"       call {label}(p,3d0,bt,ct)\n       print *,bt,ct\n")
            inputs = decl+f'      integer, parameter::sa={a},sb={b}'
            src = (HERE/'charged.f').read_text().replace('@INPUTS@',inputs)
            src = src.replace('@DECLARATIONS@','').replace('@EXCHANGE@','').replace('@DIVISOR@','4')
            routines.append(src.replace('os_ew_shift',label).replace('*16','*8').replace('_16','_8'))
        text = main+''.join(calls)+'      enddo\n      end\n'+''.join(routines)
        rows,expected = [],[]
        s=400
        ea,eb=(s-16)/40,(s+16)/40
        k=math.sqrt(ea*ea-9)
        for z in (-.8,.07,.65):
            t=-2*k*k*(1-z)
            rows.append(f'{ea} 0 0 {k} {eb} 0 0 {-k} {ea} {k*math.sqrt(1-z*z)} 0 {k*z}')
            born=2*((s-34)**2+(s+t-34)**2+2*t*34)/(t*t)
            expected.extend([born]*4)
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch)
            (path/'probe.f').write_text(text)
            subprocess.run(['gfortran','-ffixed-line-length-none','probe.f','-o','probe'],cwd=path,check=True)
            values = subprocess.check_output([path/'probe'],input='\n'.join(rows)+'\n',text=True)
        self.assertEqual(len(values.splitlines()),len(expected))
        for row,born in zip(values.splitlines(),expected):
            bt,finite,pole = map(float,row.split())
            self.assertAlmostEqual(bt/born,1,places=12)
            self.assertAlmostEqual(finite/born,.5,places=12)
            self.assertEqual(pole,0.)


if __name__=='__main__':
    unittest.main()
