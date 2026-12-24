#!/usr/bin/env python3
"""Replay a compiled native EW export against the standalone MadLoop points.

Run python3 ew-point.py [--qp] /path/to/refAhu [other_exports ...]
after native.py --order QED. Runs in a private copy of each export.
--qp requests MadLoop's higher-precision rescue at every fixed point.
Both the normal DP and rescued QP stability checks remain active.
The point executable links the same virtual, counterterms and parameter
objects as check_poles. Use the standalone points and scales for comparison.
"""
import argparse
import csv
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

REFERENCE = Path(__file__).resolve().parents[2]/'checks/neutral-charged-madloop/ew-averaged.csv'


def request_quadruple(sub):
    virt, = sub.glob('V0_*')
    path = virt/'loop_matrix.f'
    if path.is_symlink():
        raise ValueError('Require private MadLoop matrix source')
    text = path.read_text()
    # The first test in loop_matrix concerns QP results. Change only
    # the DP test that switches to the next available reduction tool.
    gate = 'IF(MAXVAL(ACC).GE.MLSTABTHRES) THEN\n            I_LIB=I_LIB+1'
    if text.count(gate)!=1:
        raise ValueError('Unexpected MadLoop DP rescue gate')
    path.write_text(text.replace(gate,gate.replace('IF(','IF(QP_TOOLS_AVAILABLE.OR.')))
    subprocess.run(['make','-j1','-C',virt.name],cwd=sub,check=True,
                   stdout=subprocess.DEVNULL)


def build(sub,qp,gs=None):
    if qp:
        request_quadruple(sub)

    source = (sub/'check_poles.f').read_text()
    start = source.index('                  call rambo(0, nexternal-nincoming-1, energy')
    end = source.index('                  p_born(0,1) = (energy**2+pmass(1)**2', start)
    source = source[:start] + """                  prambo(0,1) = energy/2d0
     $               +(pmass(3)**2-pmass(4)**2)/(2d0*energy)
                  prambo(0,2) = energy-prambo(0,1)
                  prambo(1,1) = dsqrt(1d0-ccos**2)
     $               *dsqrt(prambo(0,1)**2-pmass(3)**2)
                  prambo(2,1) = 0d0
                  prambo(3,1) = ccos
     $               *dsqrt(prambo(0,1)**2-pmass(3)**2)
                  prambo(1:3,2) = -prambo(1:3,1)
""" + source[end:]
    for old, new in [
        ('double precision ren_scale, energy','double precision ren_scale, energy, ccos'),
        ('ren_scale = energy/2.0d0','read(*,*) energy,ccos,ren_scale'),
        ('          npointsChecked = npointsChecked +1',
         "          print *, 'POINT ',born,virt_wgt,ret_code_ml\n"
         '          npointsChecked = npointsChecked +1'),
    ]:
        if source.count(old) != 1:
            raise ValueError('Unexpected native pole driver at '+old)
        source = source.replace(old, new)
    if gs is not None:
        # check_poles does not run the card coupling to the reference
        # scale. Set the fixed benchmark coupling before updating it.
        key='          CALL UPDATE_AS_PARAM()'
        if source.count(key)!=1 or not math.isfinite(gs) or gs<=0:
            raise ValueError('Cannot set the fixed-point strong coupling')
        source=source.replace(key,f'          g={gs:.16e}\n'.replace('e','d')+key)
    (sub/'ew-point.f').write_text(source)
    (sub/'ew-point.mk').write_text("""include makefile
EWPOINT = $(subst check_poles.o,ew-point.o,$(POLES))
ew-point: $(EWPOINT) $(libmadloop)
	$(FC) -o $@ $(EWPOINT) $(NLOLIBS) $(APPLLIBS) $(LINKLIBS) $(FJLIBS) $(FO_EXTRAPATHS) $(FO_EXTRALIBS) $(LDFLAGS)
""")
    with (sub/'ew-point-build.log').open('w') as log:
        subprocess.run(['make','-f','ew-point.mk','ew-point'],cwd=sub,check=True,
                       stdout=log,stderr=subprocess.STDOUT)


def compare(sub,row,qp):
    E,c,mu = [row[key] for key in ('energy','cosine','mu')]
    log = sub/f'ew-point-{E}.log'
    with log.open('w') as stream:
        subprocess.run(['./ew-point'],cwd=sub,check=True,text=True,timeout=180,
                       input=f'{E} {c} {mu}\n1\n-1\n',
                       stdout=stream,stderr=subprocess.STDOUT)
    result = log.read_text()
    points = re.findall(r'(?m)^\s*POINT\s+(\S+)\s+(\S+)\s+(\d+)',result)
    if len(points)!=1 or not re.search(r'NUMBER OF POINTS PASSING THE CHECK\s+1\b',result):
        raise ValueError('Native pole failure in '+str(log))
    born,finite,status = points[0]
    poles = re.findall(r'COEFFICIENT SINGLE POLE:\s+MadFKS:\s+\S+\s+OLP:\s+(\S+)',result)
    if not poles or int(status)//100 not in (2,3):
        raise ValueError('Unstable or missing coefficient in '+str(log))
    if qp and int(status)//10!=32:
        raise ValueError('QP requested but missing in '+str(log))
    reference = [float(row[key]) for key in ('born','ir_re','re')]
    errors = [abs(float(x)-y)/reference[0] for x,y in zip((born,poles[-1],finite),reference)]
    print(row['process'],row['field'],E,c,status,*[f'{x:.6g}' for x in errors])
    if not all(math.isfinite(e) and e<=tol for e,tol in zip(errors,(1e-9,1e-8,1e-5))):
        raise ValueError('Native angle mismatch in '+str(log))


def replay(folder,qp):
    sub, = (folder/'SubProcesses').glob('P0_*')
    match = re.fullmatch(r'P0_(ah|hh)_([udscbt])\2x',sub.name)
    if not match or 'call os_ew_shift(' not in (sub/'BinothLHA.f').read_text():
        raise ValueError('Expected a native-yukawa EW export')
    beam = 'Ah' if match[1]=='ah' else 'hh'
    with REFERENCE.open() as stream:
        rows = [r for r in csv.DictReader(stream) if (r['process'],r['field'])==(beam,match[2])]
    if len(rows)!=3:
        raise ValueError('Expected three independent fixed points')
    build(sub,qp)
    print('beam q E cos(theta) MadLoop_status |dBorn|/B |dpole|/B |dfinite|/B')
    for row in rows:
        compare(sub,row,qp)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('export',type=Path,nargs='+')
    parser.add_argument('--qp',action='store_true',help='Force the native QP rescue test')
    args = parser.parse_args()
    for original in args.export:
        original = original.resolve()
        with tempfile.TemporaryDirectory(dir=original.parent,prefix='ew-probe-') as work:
            folder = Path(work)
            for name in ('SubProcesses','Source','Cards','lib'):
                shutil.copytree(original/name,folder/name,symlinks=True)
            try:
                replay(folder,args.qp)
            except Exception:
                archive = Path(tempfile.mkdtemp(dir=original.parent,prefix='ew-probe-failed-'))
                for log in folder.glob('SubProcesses/P0_*/ew-point-*.log'):
                    shutil.copyfile(log,archive/log.name)
                print('Native replay failed. Logs retained in',archive,flush=True)
                raise
