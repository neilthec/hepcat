#!/usr/bin/env python3
"""Reproduce and stabilize MadFKS mixed-order charge-link soft tests.

The charge radiator is common to every Born order. Sum its links once
before multiplying MadFKS's separately computed Born total and split orders.
The native pole, soft convergence and order-sum tolerances are unchanged.
"""
import argparse
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

MARKER = 'c     Factor the common charge radiator before the Born projections.'


def check_formula(folder):
    p, = (folder/'SubProcesses').glob('P0_*/sborn_sf.f')
    text = ''.join(p.read_text().upper().replace('$','').split())
    for key in ('CHARGEPROD=CHARGES_BORN(M)*CHARGES_BORN(N)',
                'IF((M.LE.NINCOMING.AND.N.GT.NINCOMING).OR.(N.LE.NINCOMING.AND.M.GT.NINCOMING))CHARGEPROD=-CHARGEPROD',
                'IF(M.EQ.N)CHARGEPROD=CHARGEPROD/2D0',
                'WGT=DBLE(ANS_CNT(1,QED_POS))*CHARGEPROD*DBLE(GAL(1))**2',
                'AMP_SPLIT_SOFT(1:AMP_SPLIT_SIZE)=DBLE(AMP_SPLIT_CNT(1:AMP_SPLIT_SIZE,1,QED_POS))*CHARGEPROD*DBLE(GAL(1))**2'):
        if text.count(key)!=1:
            raise ValueError('Different charge-link source '+key)


def patch(folder):
    path = folder/'SubProcesses/fks_singular.f'
    if path.is_symlink() or not path.resolve().is_relative_to(folder.resolve()):
        raise ValueError('Require a private MadFKS copy')
    text = path.read_text()
    if MARKER in text:
        raise ValueError('Charge radiator already factored')
    start = text.index('      subroutine sbornsoft(')
    end = text.index('      subroutine eikonal_reduced(',start)
    src = text[start:end]
    def insert(k,change):
        nonlocal src
        if src.count(k)!=1:
            raise ValueError('Unexpected soft routine '+k)
        src = src.replace(k,change)
    insert('      double precision iden_comp',MARKER+"""
      real*16 qsum,qterm
      double precision charges_born(nexternal-1)
      common /c_charges_born/charges_born
      double complex ans_cnt(2,nsplitorders)
      common /c_born_cnt/ans_cnt
      double precision iden_comp""")
    insert('      softcontr=0d0','      softcontr=0d0\n      qsum=0')
    insert('                  softcontr=softcontr+wgt*eik*iden_comp',"""                  if (need_charge_links) then
                     qterm=real(charges_born(m),16)*charges_born(n)
                     if ((m.le.nincoming).neqv.(n.le.nincoming))
     $                   qterm=-qterm
                     if (m.eq.n) qterm=qterm/2
                     qsum=qsum+qterm*eik
                     cycle
                  endif
                  softcontr=softcontr+wgt*eik*iden_comp""")
    insert('      wgt=softcontr',"""      if (need_charge_links) then
         qsum=qsum*real(gal(1),16)**2*iden_comp
         softcontr=real(qsum*real(ans_cnt(1,qed_pos),16),8)
         amp_split(:)=real(-2*qsum*
     $       real(amp_split_cnt(:,1,qed_pos),16),8)
      endif
      wgt=softcontr""")
    path.write_text(text[:start]+src+text[end:])


def replay(original,output):
    data = (original/'test_ME_input.txt').read_text()
    if data.split()[:6]!=['2','-2','-2','100','100','0']:
        raise ValueError('Expected 100-trial native tests')
    output.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory() as td:
        folder = Path(td)
        for name in ('SubProcesses','Source','Cards','lib'):
            shutil.copytree(original/name,folder/name,symlinks=True,ignore=shutil.ignore_patterns('all_G*'))
        proc, = (folder/'SubProcesses').glob('P0_*')
        seed, = re.findall(r'with seed\s+(\d+)',(proc/'test_ME.log').read_text())
        rand = folder/'SubProcesses/randinit'
        if rand.is_symlink() or proc.is_symlink() or (proc/'randinit').resolve()!=rand:
            raise ValueError('Require private test outputs')
        rand.write_text('r='+seed)

        def run(label):
            with (output/(label+'.build')).open('w') as log:
                subprocess.run(['make','-j1','test_soft_col_limits'],cwd=proc,check=True,
                               stdout=log,stderr=subprocess.STDOUT,timeout=180)
            with (output/(label+'.log')).open('w') as out:
                result = subprocess.run(['./test_soft_col_limits'],cwd=proc,input=data.encode(),
                                        stdout=out,stderr=subprocess.STDOUT,timeout=120)
            t = (output/(label+'.log')).read_text()
            if re.findall(r'with seed\s+(\d+)',t)!=[seed]:
                raise ValueError('Not the original seed')
            return t,result.returncode
        test = folder/'SubProcesses/test_soft_col_limits.f'
        if test.is_symlink() or not test.resolve().is_relative_to(folder.resolve()):
            raise ValueError('Need a private diagnostic')
        key = "     $              error stop 'Soft split differs from sum'"
        text = test.read_text()
        if text.count(key)!=1:
            raise ValueError('Missing comparison')
        test.write_text(text.replace(key,"""     $              then
                     write(*,*)'Mismatch',fxl(i),sum(fxl_split(i,:)),
     $                   sum(abs(fxl_split(i,:)))
                     error stop 'Soft split differs from sum'
                  endif"""))
        before,rc = run('baseline')
        if not rc or 'Soft split differs from sum' not in before:
            raise ValueError('Did not reproduce original split-order failure')
        check_formula(folder)
        patch(folder)
        if 'Rationalized massive recoil boost.' not in (folder/'SubProcesses/genps_fks.f').read_text():
            import sys
            sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'native-yukawa'))
            from native import stable_recoil
            stable_recoil(folder)
        after,rc = run('stable')
        print('Seed',seed,'previous',re.findall(r'Mismatch(.*)',before),'now',
              re.findall(r'Failures:(.*)',after),flush=True)
        if rc or after.count('Sum of all orders:')!=8 or after.count('Split-order')!=32 or 'FAILED.' in after or any(
                any(map(int,row.split())) for row in re.findall(r'Failures:(.*)',after)):
            raise ValueError('Incomplete stabilized check')


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('output',type=Path)
    args = p.parse_args()
    replay(args.source.resolve(),args.output.resolve())
