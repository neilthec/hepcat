"""Collect both interference projections in one quadruple MadLoop run."""
from pathlib import Path
import re
import shlex
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'charged-decay-madloop'))
from decays import build_shell

BUFFER = """
      REAL*16 IMAGES(3,NSQUAREDSO)
      COMMON/READ_PHASE/IMAGES"""


def replace(text,old,new):
    if text.count(old)!=1:
        raise ValueError('Unexpected MadLoop expression '+old)
    return text.replace(old,new)


def capture(folder,unit,prefix):
    text = (folder/(unit+'.f')).read_text()
    if unit=='CT_interface':
        for i in (1,2,3):
            # Keep the imaginary part through CutTools normalization.
            text = replace(text,f'DBLE(RES({i}))',f'RES({i})')
    if unit=='mp_compute_loop_coefs':
        decl = '      REAL*16 ANS(3,0:NSQUAREDSO)'
        text = replace(text,decl,decl+BUFFER)
        zero = '          ANS(K,J)=ZERO'
        text = replace(text,zero,zero+'\n          IF(J.GT.0) IMAGES(K,J)=ZERO')
        temp = '                    TEMP2 = REAL(CFTOT*AMPL(K,I)*CTEMP,KIND=16)'
        text = replace(text,temp,temp+"""
                    IMAGES(K,ITEMP)=IMAGES(K,ITEMP)
     $                   +AIMAG(CFTOT*AMPL(K,I)*CTEMP)""")
    if unit=='loop_matrix':
        decl = '      COMPLEX*16 LOOPRES(3,NSQUAREDSO,NLOOPGROUPS)'
        if decl not in text:
            raise ValueError('No CutTools buffer')
        text = text.replace(decl,decl+BUFFER,1)
        add = '              ANS(J,K)=ANS(J,K)+LOOPRES(J,K,I)'
        text = replace(text,add,add+'\n              IMAGES(J,K)=IMAGES(J,K)+DIMAG(LOOPRES(J,K,I))')
    if unit=='check_sa':
        text = (HERE/'complex.f').read_text().replace('@PREFIX@',prefix)
    return text


def compile_both(name,folder,prefix,driver=None):
    lines = Path(name+'.build').read_text().splitlines()
    cmd, = [shlex.split(line) for line in lines if '-o check check_sa.o ' in line]
    for unit in ('check_sa','CT_interface','loop_matrix','mp_compute_loop_coefs'):
        stem = unit+'_complex'
        text = driver if unit=='check_sa' and driver else capture(folder,unit,prefix)
        (folder/(stem+'.f')).write_text(text)
        subprocess.run([cmd[0],'-fPIC','-ffixed-line-length-132','-c',stem+'.f'],
                       cwd=folder,check=True)
        cmd[cmd.index(unit+'.o')] = stem+'.o'
    cmd[cmd.index('check')] = 'check_dual'
    subprocess.run(cmd,cwd=folder,check=True)
    build_shell(cmd[0])
    cmd.insert(cmd.index('-lcts'),str(Path('shell.o').resolve()))
    cmd[cmd.index('check_dual')] = 'check_dual_shell'
    subprocess.run(cmd,cwd=folder,check=True)
