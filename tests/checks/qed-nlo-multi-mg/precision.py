"""Make a separate MadLoop precision replay. Never edit a live library."""
from pathlib import Path
from shutil import copytree
from build import edit
import argparse

p=argparse.ArgumentParser()
p.add_argument("target",type=Path,help="new library directory")
p.add_argument("--mode",type=int,choices=(-1,1,4),default=4)
args=p.parse_args()
copytree('lib',args.target)
for card in args.target.glob("*/MadLoopParams.dat"):
    key='CTModeRun'
    edit(card,r'^#'+key+'\n.*$','#'+key+'\n'+str(args.mode))
