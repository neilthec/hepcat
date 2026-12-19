"""Copy the installed MG5_aMC v3.8.1 into empty scratch, leaving the installation untouched."""
from pathlib import Path
import shutil
import subprocess
import sys

src = Path(sys.argv[1]).resolve()
if "version = 3.8.1" not in (src / "VERSION").read_text().splitlines():
    raise SystemExit("The adapter requires MG5_aMC 3.8.1.")
mg = Path('MG')
if mg.exists() or Path.cwd().is_relative_to(src):
    raise SystemExit('Please run in an empty directory outside the MG installation.')


def skip(path, names):
    omit = {'__pycache__'}
    if Path(path) == src:
        omit.update(['tests', 'installation-check'])
    return {f for f in names if f in omit or f.endswith('.pyc')}


def private(path):
    file = mg / path
    if not file.resolve().is_relative_to(mg.resolve()):
        raise ValueError(f"Unexpected external link to {file.resolve()}")
    return file


shutil.copytree(src, mg, symlinks=True, ignore=skip)
f = private('input/mg5_configuration.txt')
with f.open('a') as out:
    out.write('\nauto_update = 0\nautomatic_html_opening = False\nnb_core = 1\n')
# FKS assumes a QCD position in the order arrays even for a pure QED model.
# Add an empty order slot only, with the maximum QCD powers at both orders zero.
for path, marker, add in [
('interface/amcatnlo_interface.py','        # now set the squared orders\n        if not myprocdef[\'squared_orders\']:',"""        if 'QCD' not in myprocdef['split_orders'] and 'QCD' in myprocdef['model']['order_hierarchy']:
            myprocdef['split_orders'].append('QCD')

"""),
('iolibs/export_fks.py','        # keep track also of the position of QED, QCD in the order array',"""        if "QCD" in split_orders and "QCD" not in model.get("coupling_orders"):
            max_born_orders["QCD"]=max_nlo_orders["QCD"]=0

""")]:
    f = private('madgraph/' + path)
    s = f.read_text()
    if s.count(marker) != 1:
        raise ValueError(f"Unexpected MG source layout in {path}")
    f.write_text(s.replace(marker, add + marker))

# IREGI is built but unused (MLReductionLib=1 selects CutTools). Avoid
# optimizing the very large generated Fortran in an unused library.
f = private('vendor/IREGI/src/makefile_ML5_lib')
if f.exists() and not f.is_symlink():
    f.write_text(f.read_text().replace('\nFFLAGS=-O -g ', '\nFFLAGS=-O0 '))

f = private('madgraph/fks/fks_common.py')
s = f.read_text()
key = '                    for split in split_leg(leg, parts, model):'
if s.count(key) != 1:
    raise ValueError(f"Unexpected MG source layout in {f}")
f.write_text(s.replace(key, key + """
                        # A monochromatic beam of massive electrons has no
                        # photon PDF. Only keep its elastic soft splitting.
                        if not leg['state'] and not leg['massless'] and any(
                            not l['state'] and l['id'] != leg['id'] for l in split):
                            continue"""))

private('models/check_param_card.py')
subprocess.run([sys.executable, Path(__file__).with_name('qedmodel.py'), mg], check=True)
