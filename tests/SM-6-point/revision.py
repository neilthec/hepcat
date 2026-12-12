"""Build and activate a revised six-point constructor for an existing frozen model.

prepare runs on the login node from the factorization checkout; build and retry
run inside a Slurm allocation. The original native binary and model fingerprint
remain available for every revision.
"""
import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import campaign as c


digest = c.file_digest


def model_hashes(work):
    expected = {name: value for value,name in
                (line.split('  ', 1) for line in (work/'sha256.txt').read_text().splitlines())}
    if digest(work/'manifest.tsv') != expected.get('manifest.tsv'):
        raise ValueError('Frozen family manifest changed')
    files = [path for path in sorted(expected) if path.startswith(('checkout/models/', 'checkout/tests/reference-models/'))]
    if not files or any(digest(work/file) != expected[file] for file in files):
        raise ValueError('Frozen constructive/reference models differ from the original snapshot')
    return {name: expected[name] for name in files}


def version_directory(work, revision):
    if not re.fullmatch('[0-9a-f]{40}', revision):
        raise ValueError('Use the full Git commit ID for a constructor revision')
    return work/'versions'/revision


def prepare(work, revision):
    repo = c.ROOT
    if c.capture('git', '-C', repo, 'branch', '--show-current') != 'factorization':
        raise ValueError('Prepare the constructor from the factorization branch')
    revision = c.capture('git', '-C', repo, 'rev-parse', '--verify', revision+'^{commit}')
    subprocess.run(['git','-C',str(repo),'merge-base','--is-ancestor',revision,'refs/heads/factorization'],check=True)
    location = version_directory(work, revision)
    location.parent.mkdir(exist_ok=True)
    with c.locked(work/'versions.lock'):
        if (location/'source.json').is_file():
            return revision
        stage=Path(tempfile.mkdtemp(prefix='source-',dir=location.parent))
        try:
            # The native CMake project declares examples and benchmark targets
            # even for a single-target build. Archive their source, never notebooks or outputs.
            archive=stage/'source.tar.gz'
            subprocess.run(['git','-C',str(repo),'archive','--format=tar.gz','-o',str(archive),
                            revision,'csource','tests/SM-6-point','tests/*.cpp','tests/*.hpp','examples/*.cpp'],check=True)
            c.dump(stage/'source.json',dict(revision=revision,archive_sha256=digest(archive),
                                           frozen_models=model_hashes(work)))
            stage.rename(location)
        finally:
            if stage.exists():
                shutil.rmtree(stage)
    return revision


def build(work, revision, workers):
    location=version_directory(work,revision)
    cfg=c.read(work/'config.json')
    env=dict(os.environ, **cfg['environment'])
    with c.locked(location/'build.lock'):
        if (location/'binary.json').is_file():
            resolve(work,revision)
            return
        source=c.read(location/'source.json')
        archive=location/'source.tar.gz'
        if source['revision'] != revision or digest(archive)!=source['archive_sha256'] or model_hashes(work)!=source['frozen_models']:
            raise ValueError('Constructor source or frozen inputs changed')
        scratch=env.get('HEPCAT_TMPDIR') or env.get('SLURM_TMPDIR') or tempfile.gettempdir()
        if not c.disk_ok(scratch,cfg):
            raise ValueError('Insufficient temporary build space')
        with tempfile.TemporaryDirectory(prefix='hepcat-sm6-build-',dir=scratch) as tmp:
            root=Path(tmp)
            subprocess.run(['tar','-xzf',str(archive),'-C',str(root)],check=True)
            cmake=env.get('HEPCAT_CMAKE','cmake')
            target='hepcat-sm-six-point'
            commands=[[cmake,'-S',str(root/'tests/SM-6-point'),'-B',str(root/'build'),
                       '-DCMAKE_BUILD_TYPE=Release','-DBUILD_TESTING=OFF'],
                      [cmake,'--build',str(root/'build'),'--target',target,'--parallel',str(workers)]]
            with (location/'build.log').open('w') as log:
                for cmd in commands:
                    subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
            candidate=location/'native.tmp'
            shutil.copy2(root/'build'/target,candidate)
            os.replace(candidate,location/'native')
            c.dump(location/'binary.json',dict(revision=revision,sha256=digest(location/'native'),
                    archive_sha256=source['archive_sha256'],model_manifest=digest(work/'sha256.txt'),
                    build_job=os.environ.get('SLURM_JOB_ID'),commands=commands))


def resolve(work,revision):
    location=version_directory(work,revision)
    receipt=c.read(location/'binary.json')
    if receipt['revision']!=revision or receipt['model_manifest']!=digest(work/'sha256.txt'):
        raise ValueError('Revised constructor belongs to a different model snapshot')
    if model_hashes(work)!=c.read(location/'source.json')['frozen_models']:
        raise ValueError('Frozen input model digests changed')
    binary=c.executable(location/'native')
    if digest(binary)!=receipt['sha256']:
        raise ValueError('Revised constructor digest changed')
    return binary,receipt


def install_pool_driver(work):
    # Queued Slurm jobs load Python at worker start. Executing workers keep
    # their existing code and the native executable already pinned for the family.
    driver=work/'pool/tools'
    if not driver.is_dir():
        return
    archive=work/'versions/worker-scripts'
    archive.mkdir(parents=True,exist_ok=True)
    with c.locked(work/'pool.lock'):
        names=('campaign.py','revision.py','pool.py')
        def snapshot(directory):
            files=[name for name in names if (directory/name).is_file()]
            hashes={name:digest(directory/name) for name in files}
            key=hashlib.sha256(repr(sorted(hashes.items())).encode()).hexdigest()
            location=archive/key
            if not location.exists():
                stage=Path(tempfile.mkdtemp(prefix='driver-',dir=archive))
                try:
                    for name in files:
                        shutil.copy2(directory/name,stage/name)
                    c.dump(stage/'files.json',hashes)
                    stage.rename(location)
                finally:
                    if stage.exists():
                        shutil.rmtree(stage)
            return location
        # Python resolves a script symlink before setting the module search path.
        # Switching this single entry atomically selects one consistent set of tools.
        running=(driver/'pool.py').resolve().parent
        previous=snapshot(running)
        target=snapshot(Path(__file__).resolve().parent)
        if previous==target:
            return
        update=Path(tempfile.mkdtemp(prefix='change-',dir=archive))
        c.dump(update/'versions.json',dict(previous=previous.name,current=target.name))
        link=update/'pool.py'
        link.symlink_to(target/'pool.py')
        os.replace(link,driver/'pool.py')


def activate(work,revision,sectors):
    resolve(work,revision)
    models=model_hashes(work)
    if c.read(version_directory(work,revision)/'source.json')['frozen_models']!=models:
        raise ValueError('Frozen models changed')
    known={s for s,_ in c.inventory(work/'manifest.tsv')}
    if not sectors or set(sectors)-known:
        raise ValueError('Select at least one known sector')
    install_pool_driver(work)
    path=work/'active-constructors.json'
    with c.locked(work/'versions.lock'):
        selected=c.read(path) if path.exists() else {}
        for sector in sectors:
            selected[sector]=revision
        c.dump(path,selected)


def adopt(work, input_record):
    """Reuse an external run only for the exact expressions and frozen input snapshot recorded at launch."""
    record=c.read(input_record)
    families=c.inventory(work/'manifest.tsv')
    (sector,family),= [key for key in families if key[1]==record['family']]
    members=families[sector,family]
    folder=work/'sectors'/sector/family
    native=folder/'native'
    cfg=c.read(work/'config.json')
    source=Path(record['directory'])
    if record['points']!=100000 or c.marker(source)!='EXTERNAL_PASS':
        raise ValueError('Independent external run is incomplete')
    if record['manifest']!=digest(work/'sha256.txt') or record['external_sha256']!=digest(work/'external'):
        raise ValueError('External run used a different executable or input snapshot')
    model_hashes(work)
    with c.locked(folder/'lock'):
        if c.external_pass(folder,members,cfg.get('with_calchep',False)):
            return
        if (any(not c.native_pass(native/h,legs) for h,legs in members.items())
            or {h:digest(native/h/'amplitude.expr') for h in members}!=record['native']):
            raise ValueError('The signed campaign expressions differ from the external run inputs')
        attempt=Path(tempfile.mkdtemp(prefix='adopt-',dir=folder))
        out=attempt/'external'
        out.mkdir()
        names=(*c.EXTERNAL_REPORTS,*c.CALCHEP_REPLAY,'status')
        for name in names:
            if (source/name).is_file():
                shutil.copy2(source/name,out/name)
        argv=[cfg['python'],work/'checkout'/c.EXTERNAL_CHECKERS[0],out,100000,record['seed']]
        with_calchep=cfg.get('with_calchep',False) or record.get('with_calchep',False)
        if with_calchep:
            argv.append('--with-calchep')
        rc=c.run_to_log(argv,attempt/'recheck.log',dict(os.environ,**cfg['environment']))
        if rc:
            raise ValueError('Independent engine counts, seed or precision replay failed verification')
        c.seal_external(out,native,members,with_calchep)
        c.dump(out/'external-input.json',record)
        shutil.copy2(input_record,attempt/'source-input.json')
        if (folder/'summary.json').exists():
            shutil.copy2(folder/'summary.json',attempt/'previous-summary.json')
        if (folder/'external').exists():
            (folder/'external').rename(attempt/'previous-external')
        out.rename(folder/'external')
        c.dump(folder/'summary.json',dict(status='EXTERNAL_PASS',errors=[],attempt=attempt.name,
               source=str(input_record),job=record.get('slurm_job')))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['prepare','build','activate','retry','adopt'])
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--revision')
    p.add_argument('--external-input',type=Path)
    p.add_argument('--sector',action='append',default=[])
    p.add_argument('--family')
    p.add_argument('--seed',type=int)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--native-stage',action='store_true',help='Finish the signed native retry before scheduling the independent comparisons')
    a=p.parse_args()
    work=a.work.resolve()
    if a.workers<1:
        p.error('--workers must be positive')
    if a.action=='adopt':
        if not a.external_input:
            p.error('Supply the input record created at external job launch')
        adopt(work,a.external_input)
        return 0
    if not a.revision:
        p.error('Select a constructor revision')
    if a.action=='prepare':
        print(prepare(work,a.revision))
    elif a.action=='build':
        build(work,a.revision,a.workers)
    elif a.action=='activate':
        activate(work,a.revision,a.sector)
    else:
        matches=[s for s,f in c.inventory(work/'manifest.tsv') if f==a.family]
        if len(matches)!=1 or a.sector and a.sector!=matches:
            p.error('Supply a family from the campaign manifest')
        cfg=c.read(work/'config.json')
        cfg['cpus']=a.workers
        if a.native_stage:
            cfg['external']=False
        if a.seed is not None:
            cfg['seed']=a.seed
        return c.family_worker(work,cfg,matches[0],a.family,c.read(work/'state.json')['plan'],a.revision)
    return 0


if __name__=='__main__':
    sys.exit(main())
