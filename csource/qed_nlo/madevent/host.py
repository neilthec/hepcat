"""Make MadEvent phase-space hosts for labeled external legs.
Actual spin sums and symmetry factors come from HEPCAT.
"""
from pathlib import Path
import shutil
import subprocess
import sys

FOLDER = {4: 'two', 5: 'three', 6: 'four', 7: 'five'}
LEGS = tuple(range(1,8))
# k8 creates the complete final state. The other virtual scalars are
# outside the physical range so that MadEvent samples a single channel.
INTERNAL = (9,10,11)


def generate(source,work,dimensions=(4,5)):
    source=Path(source).resolve()
    mg=work/'MG'
    if not (source/'bin/mg5_aMC').is_file() or source in work.resolve().parents:
        raise ValueError('Choose a working directory separate from MadGraph')
    shutil.copytree(source,mg,symlinks=True,ignore=shutil.ignore_patterns('tests','.git','__pycache__','*.pyc','installation-check'))
    cfg=mg/'input/mg5_configuration.txt'
    if cfg.is_symlink(): raise ValueError('Need local MadGraph configuration')
    with cfg.open('a') as f:f.write('\nauto_update = 0\nautomatic_html_opening = False\nnb_core = 1\n')
    model=mg/'models/HCphase'
    model.mkdir()
    for name in ['__init__','function_library','object_library','coupling_orders','couplings','lorentz','particles','parameters']:
        shutil.copyfile(mg/'models/sm'/(name+'.py'),model/(name+'.py'))
    with (model/'parameters.py').open('a') as f:
        for i in LEGS+INTERNAL:
            f.write(f"\nHM{i}=Parameter(name='HM{i}',nature='external',type='real',value={10.0 if i in INTERNAL else 1.},texname='M{i}',lhablock='MASS',lhacode=[{990000+i}])\n")
    with (model/'particles.py').open('a') as f:
        f.write("from object_library import all_particles,Particle\nimport parameters as P\n")
        for i in range(1,12):
            mass='ZERO' if i==8 else 'HM'+str(i)
            f.write(f"k{i}=Particle(pdg_code={990000+i},name='k{i}',antiname='k{i}',spin=1,color=1,mass=P.{mass},width=P.ZERO,texname='k{i}',antitexname='k{i}',charge=0)\n")
    with (model/'vertices.py').open('w') as f:
        f.write("from object_library import all_vertices,Vertex\nimport particles as P\nimport couplings as C\nimport lorentz as L\n")
        # k8 emits the last particle first, followed by the remaining
        # particles in reverse label order. A real photon is always last.
        vertices=[(1,2,8),(8,3,4),(9,3,4)]
        for i in (5,6,7):
            vertices.append((8,i,i+4))
            if i<7:vertices.append((i+5,i,i+4))
        for i,ids in enumerate(vertices):
            legs=','.join('P.k'+str(j) for j in ids)
            f.write(f"V{i}=Vertex(name='V{i}',particles=[{legs}],color=['1'],lorentz=[L.SSS1],couplings={{(0,0):C.GC_1}})\n")
    card=work/'host.mg5'
    with card.open('w') as f:
        f.write("""set automatic_html_opening False
set auto_update 0
set nb_core 1
set group_subprocesses False
import model HCphase-full
""")
        for n in dimensions:
            f.write("generate k1 k2 > "+" ".join(f"k{i}" for i in range(3,n+1))+"\n")
            f.write(f"output madevent {FOLDER[n]} -f\n")
        f.write("quit\n")
    with (work/'generate.log').open('w') as f:
        subprocess.run(['MG/bin/mg5_aMC','host.mg5'],cwd=work,check=True,stdout=f,stderr=subprocess.STDOUT)
    for n in dimensions:
        if not (work/FOLDER[n]/'bin/madevent').is_file():
            raise RuntimeError('MadEvent export failed. See generate.log')


if __name__=='__main__':generate(sys.argv[1],Path.cwd(),tuple(FOLDER))
