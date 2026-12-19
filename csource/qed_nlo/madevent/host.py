"""Make MadEvent phase-space hosts. The dummy legs are distinct to avoid
implicit permutations. Actual spin sums and symmetry factors come from HEPCAT."""
from pathlib import Path
import subprocess,sys,shutil
def generate(source,work):
    source=Path(source).resolve()
    mg=work/'MG'
    if not (source/'bin/mg5_aMC').is_file() or source in work.resolve().parents:
        raise ValueError('Choose a working directory separate from MadGraph')
    shutil.copytree(source,mg,symlinks=True,ignore=shutil.ignore_patterns('tests','.git','__pycache__','*.pyc','installation-check'))
    cfg=mg/'input/mg5_configuration.txt'
    assert not cfg.is_symlink()
    with cfg.open('a') as f:f.write('\nauto_update = 0\nautomatic_html_opening = False\nnb_core = 1\n')
    model=mg/'models/HCphase'
    model.mkdir()
    for name in ['__init__','function_library','object_library','coupling_orders','couplings','lorentz','particles','parameters']:
        shutil.copyfile(mg/'models/sm'/(name+'.py'),model/(name+'.py'))
    # Independent mass inputs for each beam and outgoing leg. p5 is always massless.
    with (model/'parameters.py').open('a') as f:
        for i in [1,2,3,4,7]:
            f.write(f"\nHM{i}=Parameter(name='HM{i}',nature='external',type='real',value={10.0 if i==7 else 1.},texname='M{i}',lhablock='MASS',lhacode=[{990000+i}])\n")
    with (model/'particles.py').open('a') as f:
        f.write("from object_library import all_particles,Particle\nimport parameters as P\n")
        for i in range(1,8):
            mass='ZERO' if i in (5,6) else 'HM'+str(i)
            f.write(f"k{i}=Particle(pdg_code={990000+i},name='k{i}',antiname='k{i}',spin=1,color=1,mass=P.{mass},width=P.ZERO,texname='k{i}',antitexname='k{i}',charge=0)\n")
    with (model/'vertices.py').open('w') as f:
        f.write("from object_library import all_vertices,Vertex\nimport particles as P\nimport couplings as C\nimport lorentz as L\n")
        for i,ids in enumerate(['126','634','657','734']):
            legs=','.join('P.k'+j for j in ids)
            f.write(f"V{i}=Vertex(name='V{i}',particles=[{legs}],color=['1'],lorentz=[L.SSS1],couplings={{(0,0):C.GC_1}})\n")
    card=work/'host.mg5'
    card.write_text("""set automatic_html_opening False
set auto_update 0
set nb_core 1
set group_subprocesses False
import model HCphase-full
generate k1 k2 > k3 k4
output madevent two -f
generate k1 k2 > k3 k4 k5
output madevent three -f
quit
""")
    with (work/'generate.log').open('w') as f:
        subprocess.run(['MG/bin/mg5_aMC','host.mg5'],cwd=work,check=True,stdout=f,stderr=subprocess.STDOUT)
    for channel in ['two','three']:
        if not (work/channel/'bin/madevent').is_file():raise RuntimeError('MadEvent export failed. See generate.log')
if __name__=='__main__':generate(sys.argv[1],Path.cwd())
