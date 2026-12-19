"""Build, from freshly generated MG5 standalone output, independent QED libraries."""
import argparse, os, math, re, shutil, subprocess, sys
from pathlib import Path
from setup import channels, token

HERE = Path(__file__).resolve().parent
DARWIN = sys.platform == 'darwin'
DYNLINK = ['-dynamiclib'] if DARWIN else ['-shared', '-Wl,-Bsymbolic']
LIB = Path("lib").resolve()


def command(cwd, *args):
    print(cwd, *args, flush=True)
    with (cwd/'comparison.log').open('a') as log:
        subprocess.run(args, cwd=cwd, stdout=log, stderr=subprocess.STDOUT, check=True)


def edit(path, pattern, value):
    s,n = re.subn(pattern, value, path.read_text(), flags=re.MULTILINE)
    if n != 1:
        raise ValueError(f"Expected one match for {pattern} in {path}, got {n}")
    path.write_text(s)


def parameters(folder):
    for key,value in [('Me','1.0'), ('yme','1.0'), ('aEWM1','137.035999084')]:
        edit(folder/'Cards/param_card.dat',r'^(\s*\d+\s+)\S+(\s+# '+key+r'\s*$)',
             lambda m:m[1]+value+m[2])


def denominator(s, legs):
    den = int(re.search(r'DATA IDEN/\s*(\d+)', s)[1])
    if den != 4*math.prod(math.factorial(legs[2:].count(x)) for x in 'eEa'):
        raise ValueError(f'Unexpected averaging for {legs}: {den}')
    return den//4


def virtual(legs, mode):
    tag = token(legs)
    root = Path('V'+tag)
    p, = root.glob('SubProcesses/P0_*')
    # The external-leg CT identifier in MG 3.8.1 contains a minus sign.
    for directory in [root/'Source/MODEL',p]:
        for file in directory.iterdir():
            if file.is_symlink() or file.suffix not in {'.inc','.f','.f90'}:
                continue
            text = file.read_bytes()
            if b'-_0' in text:
                file.write_bytes(text.replace(b'-_0',b'm_0'))
    parameters(root)
    for key,value in [('MLReductionLib','1'),('HelicityFilterLevel','0'),
                      ('UseLoopFilter','.FALSE.'),('CTModeInit','1'),
                      ('CTModeRun',str(mode)),('WriteOutFilters','.FALSE.')]:
        edit(root/'Cards/MadLoopParams.dat',r'^#'+key+'\n.*$','#'+key+'\n'+value)
    resource = LIB/tag
    shutil.copytree(root/'SubProcesses/MadLoop5_resources', resource, dirs_exist_ok=True)
    fac = denominator((p/'loop_matrix.f').read_text(), legs)
    if legs=='aaaaaa':
        # mg_hel indexes this table using six bits in beam-to-final order.
        configurations = (resource/'ML5_0_HelConfigs.dat').read_text().splitlines()
        table = [[int(t) for t in row.split()] for row in configurations]
        if table != [[1 if h & (1<<i) else -1 for i in range(5,-1,-1)] for h in range(64)]:
            raise ValueError('Unexpected photon helicity order')
    (p/'check_sa.f').write_text(f"""
      subroutine initialize_v(path) bind(c)
      implicit none
      include 'coupl.inc'
      character path(512)
      character(512) folder
      integer i
      do i=1,512
          folder(i:i)=path(i)
      enddo
      call setmadlooppath(folder)
      call setparamlog(.false.)
      folder='./param_card.dat'
      call setpara2(folder)
      mu_r=1d0
      call update_as_param(1)
      end

      integer function eval_v(p,w) bind(c)
      implicit none
      real*8 p(0:3,{len(legs)}),w(0:3),ans(0:3,0:1),prec(0:1)
      integer status
      call ML5_0_SLOOPMATRIXHEL_THRES(p,-1,ans,-1d0,prec,status)
      w(:)=ans(:,0)*{fac}d0
      eval_v=status
      end
""")
    mk = (p/'makefile').read_text()
    if mk.count('-o $(PROG) check_sa.o') != 1:
        raise ValueError('Unknown standalone makefile')
    (p/'compare.mk').write_text(mk.replace('-o $(PROG) check_sa.o',' '.join(DYNLINK)+' -o $(PROG) check_sa.o'))
    command(root/'Source','make','-j1','libmodel')
    command(p,'make','-f','compare.mk','-j1','GLOBAL_FLAG=-O2','PROG=virtual.so','virtual.so')
    shutil.copy2(p/'virtual.so',resource/'virtual.so')


def tree(legs,path,name,resource):
    root = path/('T'+token(legs))
    p, = root.glob('SubProcesses/P*_*')
    parameters(root)
    text = (p/'matrix.f').read_text()
    fac = denominator(text, legs)
    test='IF (GOODHEL(IHEL) .OR. NTRY .LT. 20.OR.USERHEL.NE.-1)'
    if text.count(test)!=1:
        raise ValueError("Unexpected SMATRIX template")
    (p/'unfiltered.f').write_text(text.replace(test,'IF (.TRUE.)'))
    resource = resource/name
    resource.mkdir(exist_ok=True)
    for card in ['param_card.dat', 'ident_card.dat']:
        shutil.copy2(root/'Cards'/card,resource/card)
    (p/'driver.f90').write_text(f"""
subroutine initialize_t() bind(c)
    implicit none
    call setparamlog(.false.)
    call setpara('param_card.dat')
end subroutine

subroutine eval_t(p,w) bind(c)
    implicit none
    double precision p(0:3,{len(legs)}),w
    call smatrix(p,w)
    w=w*{fac}.d0
end subroutine
""")
    command(p,'gfortran','-O3','-fPIC','-ffixed-line-length-none',*DYNLINK,
            'driver.f90','unfiltered.f','-L../../lib','-ldhelas','-lmodel',
            '-o',resource/'tree.so')


if __name__ == '__main__':
    a=argparse.ArgumentParser()
    a.add_argument('labels',nargs='*')
    a.add_argument('--mode',type=int,choices=(-1,1,4),default=None)
    a.add_argument('--tree-dir',type=Path,default=Path('.'))
    a.add_argument('--part',choices=('all','virtual','tree','shim'),default='all')
    args=a.parse_args()
    for l in args.labels or channels:
        if l not in channels: raise ValueError(l)
        tag=token(l)
        resource=LIB/tag
        resource.mkdir(parents=True,exist_ok=True)
        if args.part in ('all','virtual'):
            virtual(l,args.mode if args.mode is not None else (4 if l=='aaaaaa' else -1))
        if args.part in ('all','tree') and l!='aaaaaa':
            tree(l,args.tree_dir,'born',resource)
            tree(l+'a',args.tree_dir,'real',resource)
        if args.part in ('all','shim'):
            command(LIB,'cc','-O3','-fPIC',*DYNLINK,'-DTAG="'+tag+'"',
                    '-DINDUCED='+str(int(l=='aaaaaa')),HERE/'mg.c','-ldl','-o',tag+'.so')
