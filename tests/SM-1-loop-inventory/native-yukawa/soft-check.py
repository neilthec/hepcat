#!/usr/bin/env python3
"""Replay the native ME/ME(limit) soft test on copies of completed exports.

Use python3 soft-check.py REF1 [REF2 ...] with the same compiler environment
as native.py. The first run replays the original diagnostic. In the second
run each soft counterevent uses its own Jacobian in the sum over orders,
as it already does for the separate orders. The event side, soft currents,
random sequence and native convergence criterion are identical.
"""
import argparse
import csv
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


def require(condition, message):
    if not condition:
        raise ValueError(message)


def corrected(source):
    # Only ME/ME(limit). Do not change the shower or collinear checks.
    for index in ('1', 'i'):
        key = 'fxl({})=fx*wgt\n'.format(index)
        if index == '1':
            pos = source.index(key)
            require(source.count(key)==1, 'Unexpected first soft assignment')
        else:
            marker = 'call sreal(p1_cnt(0,1,0),zero,y_ij_fks_ev,fx)\n                  '
            require(source.count(marker+key)==1, 'Unexpected successive soft assignments')
            pos = source.index(marker+key)+len(marker)
        require(source[pos+len(key):].lstrip().startswith('wfxl({})=jac_cnt(0)'.format(index)),
                'Unexpected soft counterevent Jacobian')
        source = source[:pos]+key.replace('fx*wgt','fx*jac_cnt(0)')+source[pos+len(key):]
    # Confirm numerical agreement of both sums at every sampled distance
    # from the soft limit, independently of MadFKS's convergence criterion.
    key = '               call checkres2(limit,fxl,wlimit,wfxl,xp,lxp,'
    require(source.count(key)==2, 'Unexpected native convergence check')
    return source.replace(key, """               if (ilim.ne.2) error stop 'Expected ME soft test'
               do i=1,imax
                  if (.not.(abs(limit(i)-sum(limit_split(i,:)))
     $              .le.1d-12*sum(abs(limit_split(i,:)))))
     $              error stop 'Event split differs from sum'
                  if (.not.(abs(fxl(i)-sum(fxl_split(i,:)))
     $              .le.1d-12*sum(abs(fxl_split(i,:)))))
     $              error stop 'Soft split differs from sum'
               enddo
""" + key, 1)


def counts(text):
    seed, = re.findall(r'with seed\s+(\d+)',text)
    failures = [tuple(map(int, line.split())) for line in
                re.findall(r'Failures:([^\n]+)',text)]
    require(len(failures)==2 and all(len(f)==3 for f in failures),
            'Expected two massive emitter sectors with one real order')
    require(text.count('No collinear test for massive j_fks')==2,
            'Unexpected massive test output')
    return int(seed), failures


def replay(original,folder):
    data = (original/'test_ME_input.txt').read_text()
    require(data.split()[:6]==['2','-2','-2','100','100','0'],
            'Expected the native 100-trial ME/ME(limit) settings')
    for name in ('SubProcesses','Source','Cards','lib'):
        shutil.copytree(str(original/name),str(folder/name),symlinks=True,
                        ignore=shutil.ignore_patterns('all_G*'))
    sub, = (folder/'SubProcesses').glob('P0_*')
    require(sub.is_dir() and not sub.is_symlink(),'Require private subprocess tree')
    src = folder/'SubProcesses/test_soft_col_limits.f'
    require(not src.is_symlink() and (sub/src.name).resolve()==src,
            'Expected a private native soft-test source')
    saved = counts((sub/'test_ME.log').read_text())

    # MG writes the integration seed over the original soft-test seed.
    # Restore the latter only inside this temporary replay tree.
    rand = folder/'SubProcesses/randinit'
    require(not rand.is_symlink() and (sub/'randinit').resolve()==rand,
            'Expected a private seed file')
    rand.write_text('r='+str(saved[0]))

    def run(stage):
        path = folder/(stage+'.log')
        with path.open('w') as out:
            subprocess.run(['./test_soft_col_limits'],cwd=str(sub),input=data.encode(),
                           stdout=out,stderr=subprocess.STDOUT,check=True,timeout=90)
        return counts(path.read_text())

    baseline = run('original')
    require(saved==baseline, 'Original test seed or failure counts did not reproduce')
    src.write_text(corrected(src.read_text()))
    with (folder/'build.log').open('w') as log:
        subprocess.run(['make','-j1','test_soft_col_limits'],cwd=str(sub),check=True,
                       stdout=log,stderr=subprocess.STDOUT,timeout=120)
    new = run('corrected')
    require(new[0]==saved[0], 'Different native random seed')
    for i,(old,now) in enumerate(zip(saved[1],new[1]),1):
        require(old[1:]==now[1:], 'Split-order diagnostic changed')
        yield [original.parent.name,original.name,saved[0],i,100,old[0],old[2],now[0],now[2]]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exports',type=Path,nargs='+')
    args = parser.parse_args()
    output = csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    output.writerow(['run','export','soft_seed','sector','trials','original_sum_fail',
                     'original_split_fail','replayed_sum_fail','replayed_split_fail'])
    errors = 0
    for original in args.exports:
        with tempfile.TemporaryDirectory(prefix='madfks-soft-') as temp:
            work = Path(temp)
            try:
                for row in replay(original.resolve(),work):
                    output.writerow(row)
                    errors += row[-2]+row[-1]
                sys.stdout.flush()
            except Exception:
                for log in work.glob('*.log'):
                    print(log.name,log.read_text()[-2500:],file=sys.stderr)
                raise
    require(not errors, 'Some soft tests still failed')
