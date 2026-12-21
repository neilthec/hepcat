"""Independent shell-input replay for timelike and spacelike scalar invariants."""
from pathlib import Path
import shlex
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'charged-decay-madloop'))
from decays import build_shell


def link(name,folder):
    recipes = Path(name+'.build').read_text().splitlines()
    cmd, = [shlex.split(line) for line in recipes if '-o check check_sa.o ' in line]
    build_shell(cmd[0])
    cmd.insert(cmd.index('-lcts'),str(Path('shell.o').resolve()))
    cmd[cmd.index('check')] = 'check_shell'
    subprocess.run(cmd,cwd=folder,check=True)
