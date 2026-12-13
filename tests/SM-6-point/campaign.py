#!/usr/bin/env python3
"""Run a six-point SM inventory on Slurm, one sector at a time.

From the checkout root, after building both six-point executables and setting
HEPCAT_SPINAS_DIR and HEPCAT_MADGRAPH_DIR:
  python3 tests/SM-6-point/campaign.py start --manifest cases.tsv --work tests/results/sm6 \
    --native /path/to/hepcat-sm-six-point --external /path/to/hepcat-sm-six-validate
  python3 tests/SM-6-point/campaign.py status --work tests/results/sm6
  python3 tests/SM-6-point/campaign.py resume --work tests/results/sm6

All external checks require MadGraph. To include the CalcHEP polarization
sum, set HEPCAT_CALCHEP_DIR and add --with-calchep when starting the campaign.
Use --native-only for a first signed sweep without external software. After it
finishes, 'resume --external /path/to/hepcat-sm-six-validate --retry-incomplete'
picks up its signed expressions. --retry-incomplete similarly replays a
completed sweep's failed or interrupted families without repeating passed
helicities. To stop new waves, create WORK/STOP; remove it before resuming.
The current array can also be cancelled using scancel. Work belongs on shared
storage. Set HEPCAT_TMPDIR or SLURM_TMPDIR for ephemeral generated projects.
The campaign pauses after three distinct families fail external configuration
or need their scratch projects held for precision replay. See faults-N.json
and the families' attempt-*/scratch.json, then use resume --retry-incomplete
after resolving the cause. This starts a fresh sweep of outstanding families.
"""
import argparse
from collections import Counter
from contextlib import contextmanager
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import socket
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[2]
EXTERNAL_ENV = ('HEPCAT_SPINAS_DIR', 'HEPCAT_CALCHEP_DIR', 'HEPCAT_MADGRAPH_DIR',
                'HEPCAT_PYTHON', 'HEPCAT_CMAKE')
TOOLCHAIN_ENV = ('PATH', 'LD_LIBRARY_PATH', 'CC', 'CXX', 'FC', 'CMAKE_PREFIX_PATH')
EXTERNAL_CHECKERS = ('tests/SM-6-point/verify-external.py', 'tests/SM-5-point/native-progress.py')
MADGRAPH_REPORTS = ('madevent-config.json', 'madgraph-comparison.json', 'madgraph-comparison.log',
                    'engine-exits.tsv', 'receipt-check.log')
EXTERNAL_REPORTS = (*MADGRAPH_REPORTS, 'calchep-comparison.log')
CALCHEP_REPLAY = ('calchep-precision.json', 'calchep-precision.log', 'calchep-outliers.csv',
                  'calchep-chart.csv', 'calchep-replay.json')
DIAGNOSTICS = ('external-configure.log', 'external-build-calchep.log', 'external-build-madgraph.log',
               'calchep-precision.json', 'calchep-precision.log', 'calchep-outliers.csv', 'calchep-chart.csv',
               'calchep-comparison.log', 'madgraph-comparison.log', 'madgraph-comparison.json')


def file_digest(path):
    result = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            result.update(chunk)
    return result.hexdigest()


def dump(path, value):
    with tempfile.NamedTemporaryFile('w', dir=str(path.parent), delete=False) as f:
        json.dump(value, f, indent=2)
        f.write('\n')
    os.replace(f.name, path)


def read(path):
    return json.loads(path.read_text())


def lower_parts(table, through=5):
    """Only the declared amplitude parts needed for the lower-point cuts."""
    with table.open() as stream:
        for line in stream:
            if '|' in line:
                break
            fields = line.split()
            if fields[:1] != ['AmplitudeParts']:
                continue
            legs, count, rows = map(int, fields[1:])
            if legs < 3 or not 1 <= count <= rows:
                raise ValueError('Invalid AmplitudeParts header in ' + str(table))
            if legs <= through:
                for part in range(1, count + 1):
                    yield table.with_name(f'{table.stem}.{legs}.{part}.mdl')


def model_inputs(directory, number):
    # A part such as amps2.6.1.mdl does not belong to model 1.
    for path in sorted(directory.glob(f'*[a-z]{number}.mdl')):
        yield path
        if path.name == f'amps{number}.mdl':
            yield from lower_parts(path)


@contextmanager
def locked(path):
    with path.open('a') as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        yield


def inventory(path):
    families = {}
    names = {}
    with path.open(newline='') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            sector, family, helicity = (row[k] for k in ('sector', 'family', 'helicity'))
            legs = row['legs'].split(',')
            if (not all(re.fullmatch(r'[A-Za-z0-9_+-][A-Za-z0-9_.+-]*', token)
                        for token in (sector, family)) or not re.fullmatch('none|[+-]+', helicity)
                    or len(legs) != 6 or not all(legs)):
                raise ValueError('Invalid six-point inventory row: ' + repr(row))
            if names.setdefault(family, sector) != sector:
                raise ValueError('Family ID appears in two sectors: ' + family)
            members = families.setdefault((sector, family), {})
            if helicity in members:
                raise ValueError('Repeated helicity: %s %s' % (family, helicity))
            members[helicity] = legs
    if not families:
        raise ValueError('Empty inventory')
    return families


def capture(*args):
    return subprocess.check_output(list(map(str, args)), universal_newlines=True).strip()


def executable(path):
    path = Path(path).resolve()
    if not path.is_file() or not os.access(str(path), os.X_OK):
        raise ValueError('Executable unavailable: ' + str(path))
    return path


def freeze(work, a):
    if capture('git', '-C', ROOT, 'branch', '--show-current') != 'factorization':
        raise ValueError('Start the SM campaign from the factorization branch')
    if a.parallel < 1 or a.wave_size < 1 or a.cpus < 1 or a.min_free_gb < 0:
        raise ValueError('Invalid resource request')
    if bool(a.external) == bool(a.native_only):
        raise ValueError('Choose --external EXECUTABLE or --native-only')
    families = inventory(a.manifest)
    missing = set(a.sector or []) - {s for s, _ in families}
    if missing:
        raise ValueError('Unknown sectors: ' + ', '.join(sorted(missing)))
    native = executable(a.native)
    ext = executable(a.external) if a.external else None
    revision = capture('git', '-C', ROOT, 'rev-parse', 'HEAD')
    env = {k:os.environ[k] for k in EXTERNAL_ENV + TOOLCHAIN_ENV if k in os.environ}
    # The external runner usually locates sister installations relative to
    # its checkout. Preserve those locations when giving it a frozen model.
    for key, path in [('HEPCAT_SPINAS_DIR', ROOT.parent/'spinas'),
                      ('HEPCAT_MADGRAPH_DIR', ROOT.parent/'MadGraph'),
                      ('HEPCAT_CALCHEP_DIR', ROOT.parent/'CalcHEP/calchep_3.9.2')]:
        env.setdefault(key, str(path))
    work.mkdir(parents=True, exist_ok=True)
    # Allow signed pilot receipts under sectors/. Never overwrite an existing
    # campaign, its executables or its manifest when adopting these results.
    for name in ('config.json', 'checkout', 'native', 'external', 'campaign.py',
                 'manifest.tsv', 'sha256.txt', 'state.json'):
        if (work/name).exists():
            raise ValueError('Existing campaign file: ' + str(work/name))
    frozen = work/'checkout'
    (frozen/'models').mkdir(parents=True)
    for i in (1, 2):
        for prefix in ('amps', 'vars', 'func', 'prtcls', 'extlib'):
            model = ROOT/'models'/('{}{}.mdl'.format(prefix, i))
            shutil.copy2(str(model), str(frozen/'models'/model.name))
            if prefix == 'amps':
                for part in lower_parts(model):
                    shutil.copy2(str(part), str(frozen/'models'/part.name))
    for sub in ('source/internal/export', 'csource/external_templates',
                'tests/reference-models/calchep', 'tests/reference-models/madgraph'):
        (frozen/sub).parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(str(ROOT/sub), str(frozen/sub), ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    for checker in EXTERNAL_CHECKERS:
        if ext or (ROOT/checker).is_file():
            (frozen/checker).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(str(ROOT/checker), str(frozen/checker))
    shutil.copy2(str(native), str(work/'native'))
    if ext:
        shutil.copy2(str(ext), str(work/'external'))
    shutil.copy2(str(a.manifest), str(work/'manifest.tsv'))
    shutil.copy2(__file__, str(work/'campaign.py'))
    for helper in ('pool.py','revision.py'):
        shutil.copy2(Path(__file__).with_name(helper), work/helper)
    (work/'sectors').mkdir(exist_ok=True)
    (work/'logs').mkdir(exist_ok=True)
    digests = []
    for f in sorted(list(frozen.rglob('*')) + [work/'native', work/'manifest.tsv'] + ([work/'external'] if ext else [])):
        if f.is_file():
            digests.append(file_digest(f) + '  ' + str(f.relative_to(work)))
    (work/'sha256.txt').write_text('\n'.join(digests) + '\n')
    dump(work/'config.json', dict(revision=revision, source=str(ROOT), environment=env, external=bool(ext),
         with_calchep=a.with_calchep, cpus=a.cpus, mem=a.mem, partition=a.partition, wall=a.time,
         parallel=a.parallel, wave_size=a.wave_size, sectors=a.sector, min_free_gb=a.min_free_gb,
         seed=a.seed if a.seed is not None else time.time_ns() % (2**30),
         python=sys.executable, account=a.account))


def marker(path):
    try:
        return (path/'status').read_text().strip()
    except FileNotFoundError:
        return ''


def native_pass(path, legs, points=100000, expected_seed=None):
    if marker(path) != 'NATIVE_PASS':
        return False
    try:
        inputs = (path/'inputs.txt').read_text().splitlines()
        if ('All-incoming legs ' + ' '.join(legs) not in inputs or f'Points {points}' not in inputs
                or not (path/'amplitude.expr').stat().st_size):
            return False
        seed = next(line[5:] for line in inputs if line.startswith('Seed '))
        if expected_seed is not None and seed != str(expected_seed):
            return False
        rows = (path/'validation.txt').read_text().splitlines()
        if f'Seed {seed}, requested points {points}' not in rows:
            return False
        data = [r.split('\t') for r in rows if '\t' in r and not r.startswith('Kind\t')]
        for tag in ('Feynman', 'FinalReduction'):
            matches = [r for r in data if r[0] == tag]
            # HEPCAT issues a reduction comparison only when the expression changed.
            if tag == 'FinalReduction' and not matches:
                continue
            if len(matches) != 1 or matches[0][1:3] != ['PASS', str(points)] or matches[0][4] != '0':
                return False
        return not any('FAIL' in r[:3] or 'UNRESOLVED' in r[:3] for r in data)
    except (FileNotFoundError, StopIteration, IndexError):
        return False


def disk_ok(work, cfg):
    return shutil.disk_usage(str(work)).free >= cfg['min_free_gb'] * 10**9


def required_reports(path, with_calchep=False):
    # Accept a missing CalcHEP log only when the validator explicitly skipped
    # CalcHEP. A truncated or edited combined receipt must never be downgraded.
    exits = (path/'engine-exits.tsv').read_text().splitlines()
    if exits == ['configuration\tcalchep\tmadgraph', '0\t0\t0']:
        return EXTERNAL_REPORTS
    if not with_calchep and exits == ['configuration\tcalchep\tmadgraph', '0\tSKIPPED\t0']:
        return MADGRAPH_REPORTS
    raise ValueError('Incomplete external engine exits')


def external_pass(folder, members, with_calchep=False):
    ext = folder/'external'
    if marker(ext) != 'EXTERNAL_PASS':
        return False
    try:
        seal = read(ext/'receipt-files.json')
        if set(seal['native']) != set(members) or not set(required_reports(ext,with_calchep)).issubset(seal['reports']):
            return False
        for name, expected in seal['reports'].items():
            if file_digest(ext/name) != expected:
                return False
        for h, legs in members.items():
            native = folder/'native'/h
            if not native_pass(native,legs) or file_digest(native/'amplitude.expr') != seal['native'][h]:
                return False
        return True
    except (FileNotFoundError, KeyError, ValueError):
        return False


def seal_external(path, native, members, with_calchep=False):
    files = list(required_reports(path,with_calchep)) + [s for s in CALCHEP_REPLAY if (path/s).is_file()]
    dump(path/'receipt-files.json', dict(
        reports={s:file_digest(path/s) for s in files},
        native={h:file_digest(native/h/'amplitude.expr') for h in members}))


def run_to_log(argv, log, env):
    with log.open('w') as f:
        print('Command: ' + ' '.join(shlex.quote(str(s)) for s in argv), file=f, flush=True)
        try:
            return subprocess.call(list(map(str, argv)), stdout=f, stderr=subprocess.STDOUT, env=env)
        except (FileNotFoundError, PermissionError) as error:
            print(str(error), file=f)
            return 127 if isinstance(error, FileNotFoundError) else 126


def record_fault(work, plan, reason, family):
    path = work/('faults-%s.json' % plan)
    with locked(work/'faults.lock'):
        faults = read(path) if path.exists() else {}
        affected = faults.setdefault(reason, [])
        if family not in affected:
            affected.append(family)
        dump(path, faults)


def halt_reason(work, plan):
    path = work/('faults-%s.json' % plan)
    if path.exists():
        for reason, families in read(path).items():
            if len(families) >= 3:
                return '%s (%d families): %s' % (reason, len(families), ', '.join(families[:3]))
    return ''


def external_attempt(work, cfg, plan, family, attempt, native, scratch, env, *, validator=None):
    binary = work/'external' if validator is None else executable(validator)
    # Only remove the private directory created below. Never sweep /tmp, nor
    # trust a path supplied by an external report when deciding what to erase.
    private = Path(tempfile.mkdtemp(prefix='hepcat-sm6-job-', dir=str(scratch)))
    location = dict(node=socket.gethostname(), path=str(private), state='active')
    dump(attempt/'scratch.json', location)
    out = attempt/'external'
    # These hashes bind an independent job to the actual expressions it read.
    record = dict(family=family, points=100000, seed=cfg['seed'], directory=str(out),
                  with_calchep=cfg.get('with_calchep',False),
                  native={p.name: file_digest(p/'amplitude.expr')
                          for p in native.iterdir() if (p/'amplitude.expr').is_file()},
                  manifest=file_digest(work/'sha256.txt'),
                  external_sha256=file_digest(binary),
                  slurm_job=os.environ.get('SLURM_JOB_ID'))
    dump(attempt/'external-input.json',record)
    argv = [binary, work/'checkout', work/'manifest.tsv', family, native,
            out, 100000, cfg['seed'], cfg['cpus']]
    if record['with_calchep']:
        argv.append('--with-calchep')
    # CalcHEP 3.9.2 gives each symbolic batch ten archive IDs. Larger batches
    # overwrite another batch's data. Zero disables partitioning (one does not).
    # Parallelism across families and the separate MadGraph job are unaffected.
    rc = run_to_log(argv, attempt/'external.log', dict(env, HEPCAT_TMPDIR=str(private), nParProc='0'))
    out.mkdir(exist_ok=True)
    # Recover compact reports even when the C++ validator could not finish
    # copying them. Both the seed and signed expressions stay on shared storage.
    replay_started = False
    for project in private.iterdir():
        if project.is_symlink() or not project.is_dir():
            continue
        replay_started |= any((project/'build').glob('precision-*'))
        for source in [project/'madevent-config.json', project/'calchep-replay.json'] + [
                project/'build'/name for name in DIAGNOSTICS]:
            if source.is_file() and not (out/source.name).exists():
                shutil.copy2(str(source), str(out/source.name))
    outliers = out/'calchep-outliers.csv'
    pending = rc != 0 and (replay_started or (out/'calchep-precision.log').is_file())
    if rc != 0:
        if outliers.exists():
            with outliers.open() as f:
                pending |= any(next(csv.DictReader(f), {}).values())
        if pending and (out/'calchep-precision.json').is_file():
            try:
                pending = read(out/'calchep-precision.json').get('Status') != 'PRECISION_REPLAY_PASS'
            except ValueError:
                pass
    if pending and any(private.iterdir()):
        location['state'] = 'held for CalcHEP precision replay'
        record_fault(work, plan, 'protected precision replays need inspection', family)
    else:
        shutil.rmtree(private)
        location['state'] = 'removed after reports were saved'
    dump(attempt/'scratch.json', location)
    exits = out/'engine-exits.tsv'
    if rc and exits.is_file():
        with exits.open() as f:
            row = next(csv.DictReader(f, delimiter='\t'), {})
        if re.fullmatch('-?[0-9]+', row.get('configuration') or '') and int(row['configuration']) != 0:
            record_fault(work, plan, 'external CMake configuration failed', family)
    if rc in (126,127):
        record_fault(work, plan, 'external executable or runtime unavailable', family)
    elif rc and (attempt/'external.log').is_file():
        with (attempt/'external.log').open(errors='replace') as f:
            for line in f:
                match = re.match(r'^FAIL building the (MadGraph|CalcHEP) validator\.', line)
                if match:
                    record_fault(work, plan, match[1] + ' validator build failed', family)
    return rc


def family_worker(work, cfg, sector, family, plan=1, native_revision=None):
    if halt_reason(work, plan):
        print('Skipping unstarted family after infrastructure halt:', family, flush=True)
        return 1
    members = inventory(work/'manifest.tsv')[(sector, family)]
    folder = work/'sectors'/sector/family
    native = folder/'native'
    native.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, **cfg['environment'])
    scratch = env.get('HEPCAT_TMPDIR') or env.get('SLURM_TMPDIR') or tempfile.gettempdir()
    env['HEPCAT_TMPDIR'] = scratch
    with locked(folder/'lock'):
        if external_pass(folder, members, cfg.get('with_calchep',False)):
            return 0
        # Pin one constructor for the entire locked family. A version activation
        # affects only workers entering a new family and never replaces the base binary.
        executable = work/'native'
        provenance = dict(revision=cfg.get('revision'), source='frozen campaign')
        selected = work/'active-constructors.json'
        if native_revision is None and selected.exists():
            native_revision=read(selected).get(sector)
        if native_revision:
            from revision import resolve
            executable,provenance=resolve(work,native_revision)
        attempt = Path(tempfile.mkdtemp(prefix='attempt-', dir=str(folder)))
        dump(attempt/'constructor.json',provenance)
        if (folder/'summary.json').exists():
            shutil.copy2(folder/'summary.json', attempt/'previous-summary.json')
        if (folder/'external').exists():
            (folder/'external').rename(attempt/'previous-external')
        errors = []
        for helicity, legs in members.items():
            saved = native/helicity
            if native_pass(saved, legs):
                continue
            if saved.exists():
                saved.rename(attempt/('previous-' + helicity))
            if not disk_ok(work, cfg):
                errors.append('Shared disk reserve reached'); break
            output = attempt/helicity
            argv = [executable, work/'checkout', output, 100000, cfg['seed'], cfg['cpus'], *legs]
            rc = run_to_log(argv, attempt/(helicity+'.log'), env)
            if rc == 0 and native_pass(output, legs):
                dump(output/'constructor.json',provenance)
                output.rename(saved)
            else:
                errors.append('%s: native exit %s' % (helicity, rc))
                if rc in (126,127):
                    record_fault(work,plan,'native executable or runtime unavailable',family)
                    break
        status = 'NATIVE_INCOMPLETE' if errors else 'NATIVE_PASS'
        if cfg['external'] and not errors:
            if not disk_ok(work, cfg) or not disk_ok(scratch, cfg):
                errors.append('Disk reserve reached before external calculation')
                status = 'EXTERNAL_INCOMPLETE'
                record_fault(work,plan,'external storage reserve reached',family)
            else:
                out = attempt/'external'
                rc = external_attempt(work,cfg,plan,family,attempt,native,scratch,env)
                if rc == 0 and marker(out) == 'EXTERNAL_PASS':
                    seal_external(out,native,members,cfg.get('with_calchep',False))
                    out.rename(folder/'external')
                    proof=read(attempt/'external-input.json')
                    proof['directory']=str(folder/'external')
                    dump(folder/'external'/'external-input.json',proof)
                    status = 'EXTERNAL_PASS'
                else:
                    errors.append('External validator exit %s' % rc)
                    status = 'EXTERNAL_INCOMPLETE'
        dump(folder/'summary.json', dict(status=status, errors=errors, attempt=attempt.name,
                                        job=os.environ.get('SLURM_JOB_ID')))
        print(sector, family, status, errors, flush=True)
        return int(bool(errors))


def groups(work, cfg):
    sectors = {}
    for (sector, family), members in inventory(work/'manifest.tsv').items():
        if cfg['sectors'] and sector not in cfg['sectors']:
            continue
        folder = work/'sectors'/sector/family
        if cfg['external']:
            if external_pass(folder, members, cfg.get('with_calchep',False)):
                continue
        elif all(native_pass(folder/'native'/h, legs) for h, legs in members.items()):
            continue
        sectors.setdefault(sector, []).append(family)
    waves = []
    for sector, families in sectors.items():
        for i in range(0, len(families), cfg['wave_size']):
            waves.append([sector, families[i:i+cfg['wave_size']]])
    return waves


def submit(work, cfg, opts, action, plan, index):
    argv = [cfg['python'], str(work/'campaign.py'), action, '--work', str(work),
            '--plan', str(plan), '--index', str(index)]
    cmd = ['sbatch','--parsable','--export=ALL','--ntasks=1','--chdir',str(work)]
    if cfg['partition']:
        cmd += ['--partition',cfg['partition']]
    if cfg['account']:
        cmd += ['--account',cfg['account']]
    cmd += opts + ['--wrap','exec ' + ' '.join(shlex.quote(s) for s in argv)]
    job = capture(*cmd).split(';',1)[0]
    if not job.isdigit():
        raise RuntimeError('Unexpected sbatch response: ' + repr(job))
    return job


def queue(work, cfg, plan, index, state):
    waves = read(work/('plan-%s.json'%plan))
    if index >= len(waves):
        state.update(done=True)
        dump(work/'state.json',state)
        print('Sweep finished. Inspect status for unresolved or interrupted families.')
        return
    cause = halt_reason(work, plan)
    if cause or (work/'STOP').exists() or not disk_ok(work, cfg):
        state.update(paused=True)
        if cause: state['halt_reason'] = cause
        dump(work/'state.json',state)
        print('Paused before next wave:', cause or 'STOP file present or shared disk reserve reached.')
        return
    sector, names = waves[index]
    if state.get('index') != index:
        state = dict(plan=plan, index=index)
    state.pop('paused', None)
    if not state.get('array'):
        opts = ['--job-name=sm6-'+sector[:20], '--array=0-%s%%%s'%(len(names)-1,cfg['parallel']),
                '--cpus-per-task',str(cfg['cpus']),'--mem',cfg['mem'],'--time',cfg['wall'],
                '--output',str(work/'logs/%A_%a.log')]
        state['array'] = submit(work,cfg,opts,'worker',plan,index)
        dump(work/'state.json',state)
    opts = ['--job-name=sm6-next','--dependency=afterany:'+state['array'],'--cpus-per-task=1',
            '--mem=512M','--time=00:15:00','--output',str(work/'logs/next-%j.log')]
    state['controller'] = submit(work,cfg,opts,'advance',plan,index)
    dump(work/'state.json',state)
    print('Sector %s, wave %s/%s, %s families, Slurm array %s, next controller %s' %
          (sector,index+1,len(waves),len(names),state['array'],state['controller']))


def new_plan(work, cfg, number):
    dump(work/('plan-%s.json'%number),groups(work,cfg))
    state = dict(plan=number, index=0)
    dump(work/'state.json',state)
    queue(work,cfg,number,0,state)


def status(work, cfg):
    totals = Counter()
    native = Counter()
    passed = Counter()
    issues = Counter()
    interrupted = Counter()
    for (sector,family), members in inventory(work/'manifest.tsv').items():
        if cfg['sectors'] and sector not in cfg['sectors']: continue
        totals[sector] += 1
        folder=work/'sectors'/sector/family
        if not folder.exists(): continue
        native[sector] += all(native_pass(folder/'native'/h, legs) for h,legs in members.items())
        passed[sector] += external_pass(folder, members, cfg.get('with_calchep',False))
        if (folder/'summary.json').exists():
            issues[sector] += bool(read(folder/'summary.json')['errors'])
        elif any(folder.glob('attempt-*')):
            interrupted[sector] += 1
    print('sector\tfamilies\tall_helicities_signed\tsigned_and_external\tfamilies_with_recorded_errors\tstarted_without_summary')
    for sector,n in totals.items():
        print(sector,n,native[sector],passed[sector],issues[sector],interrupted[sector],sep='\t')
    print(json.dumps(read(work/'state.json')))


def main():
    p = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('action',choices=['start','status','resume','worker','advance'])
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--manifest',type=Path)
    p.add_argument('--native',type=Path)
    p.add_argument('--external',type=Path)
    p.add_argument('--with-calchep',action='store_true',help='Also check CalcHEP sums for this new campaign')
    p.add_argument('--native-only',action='store_true')
    p.add_argument('--retry-incomplete',action='store_true')
    p.add_argument('--sector',action='append')
    p.add_argument('--parallel',type=int,default=4)
    p.add_argument('--pool',action='store_true',help='Share work across sectors with a global concurrency cap')
    p.add_argument('--chunk',type=int,default=8,help='Queued tasks per pool lane')
    p.add_argument('--wave-size',type=int,default=16)
    p.add_argument('--cpus',type=int,default=2)
    p.add_argument('--mem',default='8G')
    p.add_argument('--time',default='12:00:00')
    p.add_argument('--partition')
    p.add_argument('--account')
    p.add_argument('--min-free-gb',type=float,default=3)
    p.add_argument('--seed',type=int)
    p.add_argument('--plan',type=int)
    p.add_argument('--index',type=int)
    a=p.parse_args()
    if a.with_calchep and a.action!='start':
        p.error('Select --with-calchep at start. Subsequent workers inherit the campaign settings.')
    w=a.work.resolve()
    if a.action=='start':
        if not a.manifest or not a.native: p.error('start requires --manifest and --native')
        w.mkdir(parents=True, exist_ok=True)
        with locked(w/'init.lock'):
            freeze(w,a)
    cfg=read(w/'config.json')
    if a.action=='status':
        status(w,cfg); return 0
    if a.action=='start' and a.pool:
        import pool
        pool.begin(w,cfg,a.parallel,a.chunk,fresh=True)
        return 0
    if a.action=='worker':
        sector,families=read(w/('plan-%s.json'%a.plan))[a.index]
        return family_worker(w,cfg,sector,families[int(os.environ['SLURM_ARRAY_TASK_ID'])],a.plan)
    with locked(w/'dispatch.lock'):
        if a.action=='start':
            new_plan(w,cfg,1); return 0
        state=read(w/'state.json')
        plan,index=state['plan'],state['index']
        if state.get('mode')=='pool':
            if a.action=='advance':
                return 0
            if a.retry_incomplete or a.external:
                p.error('Use pool.py retry after all active jobs finish, or start a separate campaign for a revised binary.')
            import pool
            pool.resume(w,cfg)
            return 0
        if a.action=='advance':
            if a.plan==plan and a.index==index and not state.get('done'):
                queue(w,cfg,plan,index+1,state)
            return 0
        live = set()
        for line in capture('squeue','-h','-u',os.environ['USER'],'-o','%F|%i').splitlines():
            for value in line.split('|'):
                live.add(value.strip().split('_', 1)[0])
        if state.get('controller') in live or state.get('array') in live:
            if state.get('controller') not in live and state.get('array') in live:
                queue(w,cfg,plan,index,state)
            else:
                print('Already scheduled:', state)
            return 0
        if a.external and not a.retry_incomplete:
            p.error('Use --retry-incomplete when switching to external validation')
        if a.retry_incomplete:
            if a.external:
                source=executable(a.external)
                if source != (w/'external').resolve():
                    shutil.copy2(str(source), str(w/'external'))
                for checker in EXTERNAL_CHECKERS:
                    (w/'checkout'/checker).parent.mkdir(parents=True,exist_ok=True)
                    shutil.copy2(str(Path(cfg['source'])/checker),str(w/'checkout'/checker))
                dump(w/('external-%s.json'%(plan+1)),dict(
                    revision=capture('git','-C',cfg['source'],'rev-parse','HEAD'),
                    binary_sha256=hashlib.sha256((w/'external').read_bytes()).hexdigest(),
                    checker_sha256={p:hashlib.sha256((w/'checkout'/p).read_bytes()).hexdigest()
                                    for p in EXTERNAL_CHECKERS}))
                cfg['external']=True
            cfg['environment'].update({k:os.environ[k] for k in EXTERNAL_ENV + TOOLCHAIN_ENV if k in os.environ})
            dump(w/'config.json',cfg)
            new_plan(w,cfg,plan+1)
        elif state.get('done'):
            print('Sweep finished. Use --retry-incomplete to revisit remaining families.')
        else:
            next_index=index+1 if state.get('array') else index
            queue(w,cfg,plan,next_index,state)
    return 0


if __name__=='__main__':
    sys.exit(main())
