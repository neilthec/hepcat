#!/usr/bin/env python3
"""Resolve external vector poles and replay the native soft limit on a copy."""
import argparse
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


def denominator(folder,name):
    """Keep the ALOHA numerator. Replace only (p +/- k)^2 - m^2."""
    n = name[-1]
    path = folder/f'Source/DHELAS/{name}.f'
    text = path.read_text()
    block = text[text.index(f'      SUBROUTINE {name}('):]
    src = block.replace('SUBROUTINE '+name+'(', 'SUBROUTINE EXT_'+name+'(',1)
    src = src.replace(')\n      IMPLICIT NONE',',PQ,PK,SG)\n      IMPLICIT NONE\n'
                      '      REAL*8 PQ(0:3),PK(0:3),SG,RATIO,DS',1)
    a = src.index('      DENOM = COUP/')
    b = src.index('\n',src.index('))',a))
    if f'M{n} -CI' not in src[a:b] or 'REAL*8 PQ' not in src:
        raise ValueError('Unexpected external vector pole')
    return src[:a]+f"""      RATIO=PK(0)/PQ(0)
      DS=RATIO*(M{n}**2+SUM((PQ(1:3)-PK(1:3)/RATIO)**2))
      DENOM=COUP/(SG*DS+CI*M{n}*W{n})"""+src[b:]


def complementary_emission(line,waves,gluon):
    """ALOHA can build an external pole from the other three vector momenta."""
    vertex = re.fullmatch(r'      CALL (VVVV\d+P0_[1234])\(W\(1,(\d+)\),W\(1,(\d+)\),'
                          r'W\(1,(\d+)\),-?\w+,(MDL_MW|ZERO),ZERO,W\(1,\d+\)\)\n',line)
    if not vertex or len(waves)!=5 or not set(vertex.groups()[1:4])<=waves.keys():
        return
    left = [v for key,v in waves.items() if key not in vertex.groups()[1:4]]
    if len(left)!=2:
        raise ValueError('Repeated external wave at a quartic vertex')
    if gluon:
        if vertex[5]!='ZERO' or any(v[2]!='ZERO' for v in waves.values()):
            return
        q,k = sorted(left,key=lambda v:int(v[1]))
        if k[3]=='+':
            return vertex[1],k,q
        return
    if vertex[5]!='MDL_MW':
        return
    if left[0][2]!='ZERO':
        left.reverse()
    k,q = left
    if k[2]=='ZERO' and k[3]=='+' and q[2]=='MDL_MW':
        return vertex[1],k,q


def stable(folder,expected,gluon=False,*,all_gluon_pairs=False):
    proc, = (folder/'SubProcesses').glob('P0_*')
    path = proc/'matrix_1.f'
    if path.is_symlink() or not path.resolve().is_relative_to(folder.resolve()):
        raise ValueError('Need a private matrix')
    lines,waves,found = [],{},{}
    for line in path.read_text().splitlines(keepends=True):
        wave = re.fullmatch(r'      CALL VXXXXX\(P\(0,(\d+)\),(\w+),NHEL\(\d+\),([+-])1\*IC\(\d+\),W\(1,(\d+)\)\)\n',line)
        call = re.fullmatch(r'      CALL (VVV1P0_[123]|VVS1_3)\(W\(1,(\d+)\),W\(1,(\d+)\),-?\w+,(MDL_MW|ZERO),ZERO,W\(1,\d+\)\)\n',line)
        dest = re.search(r',W\(1,(\d+)\)\)\s*$',line)
        if call and call[2] in waves and call[3] in waves:
            k,q = waves[call[2]],waves[call[3]]
            if gluon:
                # In jet channels any pair of final gluons or an
                # initial and final gluon can meet at a three-gluon
                # vertex. A photon is never a leg of that vertex.
                q,k = k,q
                if all_gluon_pairs and k[3]=='-':
                    q,k = k,q
                ok = (call[1]=='VVV1P0_1' and k[2]==q[2]==call[4]=='ZERO'
                      and k[3]=='+' and (all_gluon_pairs or
                      (q[1]=='1' and k[1]=='5' and q[3]=='-')))
            else:
                ok = k[2]=='ZERO' and k[3]=='+' and q[2]==call[4]=='MDL_MW'
            if ok:
                found.setdefault(call[1],[]).append((k[1],q[1]))
                line = line.replace('CALL V','CALL EXT_V').rstrip()[:-1]
                line += f',\n     $ P(0,{q[1]}),P(0,{k[1]}),{q[3]}1D0)\n'
        if not gluon or all_gluon_pairs:
            extra = complementary_emission(line,waves,gluon)
            if extra:
                name,k,q = extra
                found.setdefault(name,[]).append((k[1],q[1]))
                line = line.replace('CALL V','CALL EXT_V').rstrip()[:-1]
                line += f',\n     $ P(0,{q[1]}),P(0,{k[1]}),{q[3]}1D0)\n'
        if dest:
            waves.pop(dest[1],None)
        if wave:
            waves[wave[4]]=wave
        lines.append(line)
    pairs = [p for name,ps in found.items() if name.startswith('VVV1P0_') for p in ps]
    if len(pairs)!=expected or len({tuple(sorted(p)) for p in pairs})!=expected:
        raise ValueError(f'Unexpected external vector calls {found} for {expected} poles')
    if not gluon and sorted(found.get('VVS1_3',()))!=sorted(pairs):
        raise ValueError('Missing scalar contribution for external W')
    if any(not set(group)<=set(pairs) for name,group in found.items() if name.startswith('VVVV')):
        raise ValueError('Unmatched complementary vector pole')
    for name in sorted(found):
        lines.append('\n'+denominator(folder,name))
    path.write_text(''.join(lines))


def verify(folder,expected,gluon):
    proc, = (folder/'SubProcesses').glob('P0_*')
    source = (proc/'matrix_1.f').read_text()
    calls = re.findall(r'^      CALL EXT_(VVV1P0_[123]|VVS1_3|VVVV\d+P0_[1234])\(',source,re.M)
    if (sum(x.startswith('VVV1P0_') for x in calls)!=expected
            or calls.count('VVS1_3')!=(0 if gluon else expected)
            or calls.count('VVV1P0_1')!=(expected if gluon else 0)):
        raise ValueError('Incorrect number of stable external vector poles')
    for name in set(calls):
        if source.count(denominator(folder,name))!=1:
            raise ValueError('Unexpected stable vector pole implementation')


class Unresolved(ValueError):
    """Native test completed but sector misses remain."""


def replay(original,output,expected,gluon,recoil,all_gluon_pairs=False,compare_real=False):
    if compare_real and recoil:
        raise ValueError('Real controls require an unchanged recoil map')
    data = (original/'test_ME_input.txt').read_text()
    if data.split()[:6]!=['2','-2','-2','100','100','0']:
        raise ValueError('Need 100-trial native tests')
    def counts(text):
        seed, = re.findall(r'with seed\s+(\d+)',text)
        failures = re.findall(r'Failures:([^\n]+)',text)
        return seed,[tuple(map(int,x.split())) for x in failures]
    output.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory() as td:
        folder = Path(td)
        for name in ('SubProcesses','Source','Cards','lib'):
            shutil.copytree(original/name,folder/name,symlinks=True,ignore=shutil.ignore_patterns('all_G*'))
        proc, = (folder/'SubProcesses').glob('P0_*')
        seed,prior = counts((proc/'test_ME.log').read_text())
        rand = folder/'SubProcesses/randinit'
        if rand.is_symlink() or proc.is_symlink() or (proc/'randinit').resolve()!=rand:
            raise ValueError('Need private seed file and subprocess')
        rand.write_text('r='+seed)
        def run(label):
            for unit in ('fort.77','fort.78'):
                if (proc/unit).is_symlink():
                    raise ValueError('Diagnostic log is a symlink')
                (proc/unit).unlink(missing_ok=True)
            logfile = output/(label+'.log')
            with logfile.open('w') as out:
                subprocess.run(['./test_soft_col_limits'],cwd=proc,input=data.encode(),stdout=out,
                               stderr=subprocess.STDOUT,check=True,timeout=120)
            for unit in ('fort.77','fort.78'):
                if (proc/unit).exists():
                    shutil.copyfile(proc/unit,output/(label+'.'+unit))
            return counts(logfile.read_text())
        if compare_real:
            import real_control
            real_control.record(folder)
            with (output/'baseline.build').open('w') as log:
                subprocess.run(['make','-j1','test_soft_col_limits'],cwd=proc,check=True,
                               stdout=log,stderr=subprocess.STDOUT,timeout=180)
        if run('baseline')!=(seed,prior):
            raise ValueError('Original failures did not replay')
        if expected:
            stable(folder,expected,gluon,all_gluon_pairs=all_gluon_pairs)
        if recoil:
            import sys
            sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'native-yukawa'))
            from native import stable_recoil
            stable_recoil(folder)
        with (output/'build.log').open('w') as log:
            subprocess.run(['make','-j1','test_soft_col_limits'],cwd=proc,check=True,
                           stdout=log,stderr=subprocess.STDOUT,timeout=180)
        new,after = run('stable')
        print('Seed',seed,'baseline',prior,'replay',after)
        if compare_real:
            labels = re.findall(r'Sum of all orders:\s+(Soft|Collinear) test\s+(\d+)',
                                (proc/'test_ME.log').read_text())
            print('Real matrix element times weight',real_control.compare(output,labels))
        if new!=seed or not prior or len(prior)!=len(after) or any(any(row) for row in after):
            raise Unresolved('Unresolved native soft comparison')


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--pairs',type=int,default=0)
    p.add_argument('--recoil',action='store_true')
    p.add_argument('--gluon',action='store_true')
    p.add_argument('--gluon-jets',action='store_true')
    p.add_argument('--compare-real',action='store_true',
                   help='Also compare the first real draw per trajectory with fixed kinematics')
    args = p.parse_args()
    if args.gluon_jets:
        args.gluon = True
    if args.pairs<0 or not args.pairs and (args.gluon or not args.recoil):
        p.error('Specify --pairs for a vector test, --recoil for the massive final-state map, or both')
    replay(args.source.resolve(),args.output.resolve(),args.pairs,args.gluon,args.recoil,args.gluon_jets,args.compare_real)
