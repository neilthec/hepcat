#!/usr/bin/env python3
"""Independent electroweak decays with massive quarks in the MadLoop EW model."""
import argparse
import csv
import os
from math import acosh, isclose, isfinite, log, pi, sqrt
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'sm-loop-madloop'))
from generate import prepare, card_value

MZ, MW, MH, MT, MB, AINV = 91.188, 80.419, 125., 173., 4.7, 132.507
CHANNELS = {'Zb': 'z > b b~', 'hb': 'h > b b~', 'tbW': 't > b w+', 'Wtb':'w+ > t b~'}
SCANS = [(MW, MH, MT, MB, MZ), (79., MH, MT, MB, MZ), (MW, 140., MT, MB, MZ),
         (MW, MH, 165., MB, MZ), (MW, MH, MT, 3.5, MZ), (MW, MH, MT, MB, MZ*2)]


def export():
    model = Path('MG/models/loop_qcd_qed_sm')
    card = (model/'restrict_with_b_mass_no_widths.dat').read_text()
    # Keep both pole switches independent while MadGraph restricts the model.
    for key, value in dict(MB=MB, ymb=MB, epsUV=1.123, epsIR=1.234,
                           MW=MW, MZ=MZ, MH=MH, MT=MT, ymt=MT,
                           aEWM1=AINV, MU_R=MZ).items():
        card = card_value(card, key, value)
    (model/'restrict_massive.dat').write_text(card)
    commands = ['set automatic_html_opening False', 'set auto_update 0',
                'set nb_core 1', 'set output_dependencies external',
                'set ninja None', 'set collier None', 'set gauge Feynman',
                'import model loop_qcd_qed_sm-massive']
    for i, reaction in enumerate(CHANNELS.values()):
        cmd = 'add process' if i else 'generate'
        commands.append(f'{cmd} {reaction} [virt=QED]')
    commands.extend(('output standalone decay -f', 'quit', ''))
    Path('decay.mg5').write_text('\n'.join(commands))
    with Path('decay.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC', 'decay.mg5'], stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    if not Path('decay/Cards/param_card.dat').is_file():
        raise RuntimeError('Export failed, see decay.log')
    counts = re.findall(r'1 Born, (\d+) loops, (\d+) R2, 2 UV', Path('decay.log').read_text())
    if counts != [('14','2'),('15','2'),('18','1'),('18','1')]:
        raise ValueError('Unexpected electroweak content, see decay.log')


def compile_probe(channel):
    suffix = {'Zb':'z_bbx', 'hb':'h_bbx', 'tbW':'t_bwp', 'Wtb':'wp_tbx'}[channel]
    folder, = Path('decay/SubProcesses').glob('P*_' + suffix)
    source = (folder/'loop_matrix.f').read_text()
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES', source)[1]
    n = re.search(r'NCOMB=(\d+)', source)[1]
    average = {'Zb':'3', 'hb':'1', 'tbW':'6', 'Wtb':'3'}[channel]
    if n != ('4' if channel == 'hb' else '12') or not re.search(r'DATA IDEN/\s*'+average+'/', source):
        raise ValueError('Unexpected helicities or color average')
    driver = (HERE/'massive.f').read_text().replace('@PREFIX@', prefix).replace('@N@', n)
    (folder/'check_sa.f').write_text(driver)
    with Path(channel+'.build').open('w') as log:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=log, stderr=subprocess.STDOUT)
    return folder


def sample(folder, channel, point, angle, mode):
    mw, mh, mt, mb, scale = point
    params = folder.parents[1]/'Cards/MadLoopParams.dat'
    text = params.read_text()
    for key, value in dict(MLReductionLib=1, HelicityFilterLevel=0,
                          UseLoopFilter='.FALSE.', WriteOutFilters='.FALSE.',
                          CTModeInit=1, CTModeRun=mode, UseQPIntegrandForCutTools='.FALSE.').items():
        text, count = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+str(value), text)
        if count != 1:
            raise ValueError('Missing '+key)
    params.write_text(text)
    card = params.with_name('param_card.dat')
    text = card.read_text()
    for key, value in dict(MW=mw, MZ=MZ, MH=mh, MT=mt, ymt=mt, MB=mb, ymb=mb, aEWM1=AINV,
                          MU_R=scale, epsUV=1, epsIR=1).items():
        text = card_value(text, key, value)
    if any(float(line.split()[2]) for line in text.splitlines() if line.startswith('DECAY ')):
        raise ValueError('Expected zero widths')
    card.write_text(text)
    run = subprocess.run(['./check'], cwd=folder, input=f'{angle}\n', text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(f'{channel}-{mw}-{mh}-{mt}-{mb}-{scale}-{angle}-{mode}.raw').write_text(run.stdout)
    run.check_returncode()
    line, = [x for x in run.stdout.splitlines() if x.startswith('VCHECK')]
    values = list(map(float, line.split()[1:]))
    if len(values) != 14 or not all(map(isfinite,values)) or values[-1] != (120 if mode == 4 else 110):
        raise ValueError('Invalid MadLoop result '+line)
    masses = {'Zb':[MZ,mb,mb], 'hb':[mh,mb,mb], 'tbW':[mt,mb,mw], 'Wtb':[mw,mt,mb]}[channel]
    if values[:9] != masses+[MZ,mw,mh,mt,mb,scale]:
        raise ValueError('Mismatched masses or scale '+line)
    born, finite, single, double = values[9:13]
    inputs = [channel,MZ,mw,mh,mt,mb,0.,scale,1/AINV]
    total = [*inputs,born,double,single,finite]
    return total,run.stdout


def real_scan(reuse, tau=False):
    reactions = {'Wtau':'w+ > vt ta+'} if tau else CHANNELS
    folder_name = 'tau' if tau else 'photon'
    restriction = 'radiative' if tau else 'massive'
    mtau = 1.777 if tau else 0.
    if not reuse:
        if tau:
            # Tree export only. The virtual tau counterterms are massless.
            model = Path('MG/models/loop_qcd_qed_sm')
            rc = (model/'restrict_massive.dat').read_text()
            rc = card_value(card_value(rc, 'MTA', mtau), 'ymtau', mtau)
            (model/'restrict_radiative.dat').write_text(rc)
        commands = ['set automatic_html_opening False', 'set auto_update 0',
                    'set nb_core 1', 'set output_dependencies external',
                    'set gauge Feynman', f'import model loop_qcd_qed_sm-{restriction}']
        for i, reaction in enumerate(reactions.values()):
            cmd = 'add process' if i else 'generate'
            commands.append(f'{cmd} {reaction} a')
        commands.extend((f'output standalone {folder_name} -f', 'quit', ''))
        Path(folder_name+'.mg5').write_text('\n'.join(commands))
        with Path(folder_name+'.log').open('w') as log:
            subprocess.run(['MG/bin/mg5_aMC', folder_name+'.mg5'], stdout=log,
                           stderr=subprocess.STDOUT, check=True)
    card = Path(folder_name)/'Cards/param_card.dat'
    text = card.read_text()
    for key, value in dict(MB=MB, ymb=MB, MW=MW, MZ=MZ, MH=MH,
                           MT=MT, ymt=MT, aEWM1=AINV).items():
        text = card_value(text, key, value)
    if tau:
        text = card_value(card_value(text,'MTA',mtau),'ymtau',mtau)
    if any(float(line.split()[2]) for line in text.splitlines() if line.startswith('DECAY ')):
        raise ValueError('Expected zero widths')
    card.write_text(text)
    rows = []
    for channel in reactions:
        mt = 25. if channel == 'Wtb' else MT
        card.write_text(card_value(card_value(text, 'MT', mt), 'ymt', mt))
        suffix = {'Zb':'z_bbxa', 'hb':'h_bbxa', 'tbW':'t_bwpa', 'Wtb':'wp_tbxa', 'Wtau':'wp_vttapa'}[channel]
        folder, = (Path(folder_name)/'SubProcesses').glob('P*_' + suffix)
        source = (folder/'matrix.f').read_text()
        average = {'Zb':'3', 'hb':'1', 'tbW':'6', 'Wtb':'3', 'Wtau':'3'}[channel]
        if not re.search(r'DATA IDEN/\s*'+average+'/', source):
            raise ValueError('Unexpected real spin or color average')
        (folder/'check_sa.f').write_text((HERE/'real.f').read_text())
        with Path('photon-'+channel+'.build').open('w') as log:
            subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                           stdout=log, stderr=subprocess.STDOUT)
        masses = {'Zb':[MZ,MB,MB], 'hb':[MH,MB,MB], 'tbW':[MT,MB,MW], 'Wtb':[MW,mt,MB], 'Wtau':[MW,0.,mtau]}[channel]
        for frac in (.0001, .19, .45, .89):
            for angle in (-.95, .35, .985):
                run = subprocess.run(['./check'], cwd=folder, input=f'{frac} {angle}\n', text=True,
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                Path(f'photon-{channel}-{frac}-{angle}.raw').write_text(run.stdout)
                run.check_returncode()
                line, = [x for x in run.stdout.splitlines() if x.startswith('RPHOTON')]
                values = list(map(float, line.split()[1:]))
                if values[:3] != masses or not all(x>0 and isfinite(x) for x in values[3:]):
                    raise ValueError('Bad photon point '+line)
                x,y,born = values[3:]
                if not isclose(x+y, frac*(masses[0]**2-(masses[1]+masses[2])**2), rel_tol=1e-12):
                    raise ValueError('Photon energy mismatch')
                rows.append([channel,MZ,MW,MH,mt,MB,mtau,MZ,1/AINV,x,y,born])
    with Path('Wtau.csv' if tau else 'real.csv').open('w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('channel mz mw mh mt mb mtau mu alpha s13 s23 born'.split())
        out.writerows(rows)


def checked(actual, target, tag, rel=1.e-8, absolute=1.e-10):
    if not isclose(actual, target, rel_tol=rel, abs_tol=absolute):
        raise ValueError(f'{tag}: got {actual}, expected {target}')


def validate_total(row, raw):
    ch, mz, mw, mh, mt, mb, _, mu, alpha, born, double, single, finite = row
    e2 = 4*pi*alpha
    sw2 = 1-(mw/mz)**2
    rb = (mb/mz)**2
    # Independent Born and massive soft pole with signed external charges.
    if ch == 'Zb':
        v = -.25+sw2/3
        tree = 4*mz**2*e2/(sw2*(1-sw2))*((1+2*rb)*v**2+(1-4*rb)/16)
        m, q = (mz, mb, mb), (0., -1/3, 1/3)
    elif ch == 'hb':
        tree = 6*(mh**2-4*mb**2)*e2*mb**2/(4*sw2*mw**2)
        m, q = (mh, mb, mb), (0., -1/3, 1/3)
    else:
        tree = e2/(4*sw2)*(((mt**2-mb**2)/mw)**2+mt**2+mb**2-2*mw**2)
        if ch == 'tbW':
            m, q = (mt, mb, mw), (-2/3, -1/3, 1.)
        else:
            tree *= -2
            m, q = (mw, mt, mb), (-1., 2/3, 1/3)
    checked(born, tree, ch+' Born', 1.e-12)
    checked(double, 0., ch+' double pole')
    pole = 0.
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        rho = abs(m[k]**2-m[i]**2-m[j]**2)/(2*m[i]*m[j])
        pole -= q[i]**2 + 2*q[i]*q[j]*acosh(rho)/sqrt(1-1/rho**2)
    checked(single, pole*alpha*tree/(2*pi), ch+' soft pole')
    # Charge diagnostic only. No external CT is used to construct HEPCAT results.
    ct, = [x for x in raw.splitlines() if x.startswith('CTCHECK')]
    ainv, delta = map(float, ct.split()[1:])
    checked(ainv, 1/alpha, 'inverse coupling')
    b = sqrt(1-4*rb)
    bottom = 4*rb - (1+2*rb)*b*log((1+b)/(1-b)) - log(rb)
    expected = (-1/3-7*log(mu/mw)+16/9*log(mu/mt)
                +40/9*(2*log(mu/mz)+5/3)+2/9*bottom)*alpha/(4*pi)
    checked(delta, expected, ch+' charge', 1.e-11, 1.e-14)


def polarized(row, raw, mode):
    channel = row[0]
    spins = {'Zb':3, 'hb':1, 'tbW':2, 'Wtb':3}[channel]
    grouped = {}
    seen = set()
    for line in raw.splitlines():
        if not line.startswith('VHEL'):
            continue
        cols = line.split()
        hel = tuple(map(int, cols[1:4]))
        if hel in seen or int(cols[-1]) != (120 if mode == 4 else 110):
            raise ValueError('Incomplete MadLoop helicity evaluation '+line)
        seen.add(hel)
        born, finite, single, double = map(float, cols[4:8])
        out = grouped.setdefault(hel[1:], [0.]*4)
        for i, x in enumerate((born, double, single, finite)):
            out[i] += x/spins
    if len(seen) != (4 if channel=='hb' else 12):
        raise ValueError('Missing MadLoop helicities')
    for i, target in enumerate(row[-4:]):
        checked(sum(v[i] for v in grouped.values()), target, channel+' helicity sum')
    return [row[:9]+list(key)+value for key,value in sorted(grouped.items())]


def scan():
    rows, helicity = [], []
    for name in CHANNELS:
        folder = compile_probe(name)
        for i,(mw,mh,mt,mb,mu) in enumerate(SCANS):
            if name == 'Wtb':
                mt = 25. if mt == MT else 35.
            point = mw,mh,mt,mb,mu
            total, raw = sample(folder,name,point,.6,4)
            validate_total(total,raw)
            spins = polarized(total,raw,4)
            if i == 0:
                central = total
            if i == len(SCANS)-1:
                checked(total[-1],central[-1]+log(4)*central[-2],name+' scale')
            rows.append(total)
            helicity.extend(spins)
            for angle, mode in ((-.27,4),(.6,1)):
                other, check = sample(folder,name,point,angle,mode)
                validate_total(other,check)
                for left, right in zip(spins,polarized(other,check,mode)):
                    if left[:-4] != right[:-4]:
                        raise ValueError('Inconsistent input or helicity ordering')
                    for x,y in zip(left[-4:],right[-4:]):
                        checked(x,y,name+' parent-averaged helicity',1.e-7,1.e-9)
            print(name,point,total[-4:],flush=True)

    inputs = 'channel mz mw mh mt mb mtau mu alpha'.split()
    outputs = 'born double_pole single_pole finite'.split()
    for path in ('virtual.csv', 'Wtb.csv', 'helicity.csv'):
        with Path(path).open('w') as f:
            out = csv.writer(f,lineterminator='\n')
            hel = path == 'helicity.csv'
            out.writerow(inputs+(['h2','h3'] if hel else [])+outputs)
            if hel:
                out.writerows(helicity)
            else:
                out.writerows(r for r in rows if (r[0]=='Wtb') == (path=='Wtb.csv'))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mg',type=Path)
    cli.add_argument('ufo',type=Path)
    cli.add_argument('--reuse',action='store_true',help='Reuse an existing private export')
    args = cli.parse_args()
    os.environ.update(MAKEFLAGS='-j1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    if args.reuse:
        os.environ['HOME'] = str(Path('home').resolve())
    else:
        prepare(args.mg.resolve(),args.ufo.resolve())
        export()
    scan()
    real_scan(args.reuse)
    real_scan(args.reuse, tau=True)
