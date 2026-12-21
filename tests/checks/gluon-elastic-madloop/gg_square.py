#!/usr/bin/env python3
"""Independent color sums when the four-gluon Born amplitude vanishes."""
from collections import Counter
from math import isfinite
from pathlib import Path
import csv
import re
import shlex
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
from four_gluons import virtual,arguments,POINTS,SPINS


def export(model='FullDecays-full'):
    virtual.physical.pair.generate('squared',['import model '+model,
        'generate g g > g g QED=0 [sqrvirt=QCD]'])


def relink(folder):
    lines = Path('squared.build').read_text().splitlines()
    command, = [shlex.split(line) for line in lines if '-o check check_sa.o ' in line]
    virtual.decays.build_shell(command[0])
    command.insert(command.index('-lcts'),str(Path('shell.o').resolve()))
    command[command.index('check')] = 'check_shell'
    subprocess.run(command,cwd=folder,check=True)

    # Repeat the massive b,t rational vertex for the light slots,
    # conserving the relative color and spin weights of each channel.
    copies = Counter()
    for path in folder.glob('mp_helas_calls_ampb_*.f'):
        src = path.read_text()
        old = re.findall(r'(?m)^ +CALL MP_R2_GG_1_0\(W.*?,R2_GGQ,AMPL.*$',src)
        if not old:
            continue
        for line in old:
            key = line.split('R2_GGQ')[0]
            quark = 'UDCS'[copies[key]]
            copies[key] += 1
            revised = line.replace('MP_R2_GG_1_0','MP_R2_GG_1_R2_GG_3_0')
            revised = revised.replace('R2_GGQ,',f'R2_GGQ,\n     $ -6.0E0_16*R2_GGQ*MDL_M{quark}**2,')
            src = src.replace(line,revised)
        dest = 'massive_'+path.name
        (folder/dest).write_text(src)
        command[command.index(path.stem+'.o')] = dest
    if sorted(copies.values())!=[4,4,4]:
        raise ValueError('Unexpected rational gluon bubbles '+str(copies))
    command[command.index('check_shell')] = 'check_massive'
    subprocess.run(command,cwd=folder,check=True)


def compile_probe():
    folder, = Path('squared/SubProcesses').glob('P*_gg_gg')
    source = (folder/'loop_matrix.f').read_text()
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIXHEL_THRES',source)[1]
    if not re.search(r'DATA IDEN/\s*512/',source):
        raise ValueError('Unexpected projection denominator')
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text((HERE/'zero.f').read_text().replace('@PREFIX@',prefix))
    with Path('squared.build').open('w') as log:
        for cwd,target in ((Path('squared/Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,
                           stderr=subprocess.STDOUT)
    relink(folder)
    return folder


def read(folder,label):
    cfg = virtual.matching_card('nu','ne')
    raw = Path('squared-'+label+'.raw')
    if folder:
        virtual.generate_log('squared',folder,cfg,4,False,label,raw,grid=POINTS)
    lines = raw.read_text().splitlines()
    inputs, = [line for line in lines if line.startswith('INPUT')]
    values = list(map(float,inputs.split()[1:]))
    if (values[:-1]!=[cfg[virtual.MASS[q]] for q in 'udcstb']+[cfg['MU_R']]
            or abs(values[-1]-virtual.GS)>1.e-14):
        raise ValueError('Unexpected masses or coupling')
    records = {}
    for line in lines:
        if not line.startswith('SQUARE '):
            continue
        _,e,c,*pol,b,sq,p,d,status = line.split()
        key = (float(e),float(c),tuple(int(h) for h in pol))
        ans = tuple(128*float(v) for v in (sq,p,d))
        if (status!='120' or not all(map(isfinite,ans)) or ans[0]<=0 or float(b)
                or key in records):
            raise ValueError('Invalid result '+line)
        records[key] = ans
    expected = {(e,c,h) for e,c in POINTS for h in SPINS if sum(h[:2])!=sum(h[2:])}
    if set(records)!=expected:
        raise ValueError('Missing helicities or points')
    return records


def run(args):
    if not (args.replay or args.reuse):
        if not Path('MG/models/FullDecays/particles.py').exists():
            virtual.decays.prepare(args.mg.resolve(),args.ufo.resolve())
        export()
    folder = None if args.replay else compile_probe()
    native = read(folder,'shell')
    matched = read(folder,'massive')
    with open('zero-born.csv','w') as f,open('zero-controls.csv','w') as g:
        w,t = (csv.writer(x,lineterminator='\n') for x in (f,g))
        key = 'energy cosine mu h1 h2 h3 h4'.split()
        w.writerow(key+['square'])
        t.writerow(key+'native_square native_pole native_double matched_square pole double'.split())
        for point in sorted(matched):
            e,c,spin = point
            values = matched[point]
            meta = [e,c,virtual.physical.inputs()['MZ'],*(2*h for h in spin)]
            if max(map(abs,values[1:]))>1.e-10*values[0]:
                raise ValueError('Nonzero poles at '+str(meta))
            w.writerow(meta+[values[0]])
            t.writerow(meta+[*native[point],*values])
    print('Validated',len(matched),'loop squares')


if __name__=='__main__':
    run(arguments(__doc__))
