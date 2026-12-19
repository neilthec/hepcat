"""Generate independent MG5_aMC 3.8.1 amplitudes in an empty scratch directory."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

channels = ("eEaaa", "aaeEa", "eaeaa", "eeeea", "eEeEa", "eaeeE",
            "eEaaaa", "aaeEaa", "eaeaaa", "eeeeaa", "eEeEaa", "eaeeEa",
            "aaeeEE", "eEeeEE", "eeeeeE", "aaaaaa")


seven = ("eEaaaaa", "eaeaaaa", "aaeEaaa", "eeeeaaa", "eEeEaaa", "eaeeEaa",
         "aaeeEEa", "eEeeEEa", "eeeeeEa", "eaeeeEE", "aaaaaaa")


def token(legs):
    """Encode electron and positron separately even on case-insensitive disks."""
    return legs.replace('e', 'm').replace('E', 'p')


def generate(labels, virtual, logname):
    commands = ["set automatic_html_opening False", "set auto_update 0",
                "set nb_core 1", "set output_dependencies external",
                "set group_subprocesses False", "set ninja None",
                "set collier None", "import model QEDmass-full"]
    for legs in labels:
        p = [{'a': 'a', 'e': 'e-', 'E': 'e+'}[i] for i in legs]
        p.insert(2, '>')
        if virtual:
            # For the pure photon case MG detects the absent Born and
            # automatically selects its standalone squared virtual output.
            p.append('[virt=QED]')
        target = ('V' if virtual else 'T') + token(legs)
        commands += ['generate ' + ' '.join(p), 'output standalone ' + target + ' -f']
    card = Path(logname+'.mg5')
    card.write_text('\n'.join(commands+['quit', '']))
    with card.with_suffix('.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC', card], check=True, stdout=log, stderr=subprocess.STDOUT)
    # MG can return status zero even when its internal command interpreter fails.
    for legs in labels:
        target = Path(('V' if virtual else 'T') + token(legs))
        matrix = 'loop_matrix.f' if virtual else 'matrix.f'
        if len(list(target.glob('SubProcesses/P*_*/'+matrix))) != 1:
            raise RuntimeError(f'{target} missing or ambiguous, inspect {logname}.log')


if __name__ == '__main__':
    source = Path(sys.argv[1]).resolve()
    if any(Path.cwd().iterdir()) or Path.cwd().is_relative_to(source):
        raise ValueError("Run in an empty directory outside MG")
    if not (source/'bin/mg5_aMC').is_file():
        raise ValueError("Specify a MadGraph5_aMC@NLO installation directory")
    shutil.copytree(source, "MG", symlinks=True, ignore=shutil.ignore_patterns(
        "__pycache__", "*.pyc", "installation-check", "QEDmass"))
    cfg = Path('MG/input/mg5_configuration.txt')
    if cfg.is_symlink():
        raise ValueError("Expected a local MG config")
    with cfg.open('a') as fp:
        fp.write('\nauto_update = 0\nautomatic_html_opening = False\nnb_core = 1\n')
    # Only CutTools is enabled in the comparison cards. Keep the build of
    # the unused but mandatory IREGI dependency small.
    mk = Path('MG/vendor/IREGI/src/makefile_ML5_lib')
    if mk.is_file() and not mk.is_symlink():
        mk.write_text(mk.read_text().replace('\nFFLAGS=-O -g ', '\nFFLAGS=-O0 '))
    model = Path(__file__).resolve().parent.parent/'qed-nlo-native/qedmodel.py'
    subprocess.run([sys.executable, model, 'MG'], check=True)
    Path('home').mkdir()
    Path('lib').mkdir()
    os.environ.update(HOME=str(Path.cwd()/'home'), MAKEFLAGS='-j1',
                      OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    labels = sys.argv[2:] or channels
    if any(l not in channels + seven for l in labels):
        raise ValueError(labels)
    charged = [legs for legs in labels if set(legs) != {'a'}]
    induced = [legs for legs in labels if set(legs) == {'a'}]
    if charged:
        generate(charged, True, 'virtual')
    if induced:
        generate(induced, True, 'induced')
    if charged:
        generate(sorted(set(charged+[l+'a' for l in charged])), False, 'tree')
