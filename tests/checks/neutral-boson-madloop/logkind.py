"""Retain binary128 in the real-input conversion inside generated MP_REGLOG."""
from pathlib import Path
import shlex
import subprocess


def relink(name,folder):
    """Build a second check executable, without editing the generated model."""
    source = Path(name,'Source/MODEL/model_functions.f')
    text = source.read_text()
    start = text.index('COMPLEX*32 FUNCTION MP_REGLOG(ARG_IN)')
    stop = text.index('COMPLEX*32 FUNCTION MP_REGLOGP(ARG_IN)',start)
    body = text[start:stop]
    old = 'ARG=CMPLX(REAL(ARG,KIND=16),0.0E0_16)'
    if body.count(old)!=1:
        raise ValueError('Check precision of the current generated MP_REGLOG')
    body = body.replace(old,old[:-1]+',KIND=16)')
    target = Path(name+'-kind.f').resolve()
    target.write_text(text[:start]+body+text[stop:])
    lines = Path(name+'.build').read_text().splitlines()
    cmd, = [shlex.split(line) for line in lines if '-o check check_sa.o ' in line]
    obj = target.with_suffix('.o')
    subprocess.run([cmd[0],'-fPIC','-ffixed-line-length-132','-c',str(target),'-o',str(obj)],
                   cwd=source.parent,check=True)
    cmd.insert(cmd.index('-lmodel'),str(obj))
    cmd.insert(cmd.index('-lcts'),str(Path('shell.o').resolve()))
    cmd[cmd.index('check')] = 'check_typed'
    subprocess.run(cmd,cwd=folder,check=True)
