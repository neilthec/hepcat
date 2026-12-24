#!/usr/bin/env python3
"""Run MG5_aMC's native fixed-order integrator on massive colorless beams."""
import argparse
import csv
import os
from pathlib import Path
import re
import shutil
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'native-top'))
import run as mg


def stable_recoil(folder):
    """Evaluate the massive final-state recoil boost without cancellation.

    For squared masses j and r of the emitter and recoiling system,
    (s+r-j)^2 - lambda(s,j,r) = 4*s*r. Rationalize the small difference
    using the conjugate sum, including its continuous massless limit.
    """
    path = folder/'SubProcesses/genps_fks.f'
    mg.check(not path.is_symlink() and path.resolve().is_relative_to(folder.resolve()),
             'Expected private recoil mapping')
    text = path.read_text()
    old = """      if(xmrec2.lt.1.d-16*shat)then
         expybst=sqrtshat*sumrec/(shat-xmj2)*
     &           (1+xmj2*xmrec2/(shat-xmj2)**2)
      else
         expybst=sumrec/(2*sqrtshat*xmrec2)*
     &           (shat+xmrec2-xmj2-shat*sqrt(cffC2))
      endif"""
    new = """c     Rationalized massive recoil boost.
      expybst=2d0*sqrtshat*sumrec/
     &        (shat+xmrec2-xmj2+shat*sqrt(cffC2))"""
    mg.check(text.count(old)==1 and
             text.count('cffC2=(1-(xmhat-xmjhat)**2)*(1-(xmhat+xmjhat)**2)')==1,
             'Unexpected massive recoil map')
    path.write_text(text.replace(old,new))


def massive_checks(folder):
    # Use the squared sum also when a beam has mass. These are consistency
    # checks. Leave their tolerances, momentum generation and flux intact.
    for name,counts in [('fks_singular.f',{'xmom':1,'pp':1,'p':2}),
                        ('fks_Sij.f',{'p':2})]:
        path=folder/'SubProcesses'/name
        text=path.read_text()
        for p,count in counts.items():
            lhs='ecmtmp=sqrt(' if p=='xmom' else 'shattmp='
            old=f'{lhs}2d0*dot({p}(0,1),{p}(0,2))'
            new=(f'{lhs}({p}(0,1)+{p}(0,2))**2\n'
                 f'     $            -sum(({p}(1:3,1)+{p}(1:3,2))**2)')
            mg.check(text.count(old)==count,'Unexpected invariant in '+name)
            text=text.replace(old,new)
        path.write_text(text)


    # check_poles generates its own momenta outside the integrator.
    path=folder/'SubProcesses/check_poles.f'
    text=path.read_text()
    start=text.index('                  p_born(0,1) = energy/2d0')
    end=text.index('              endif',start)
    mg.check('pmass(2)' in text[start:end],'Unexpected beam construction')
    path.write_text(text[:start]+"""                  p_born(0,1) = (energy**2+pmass(1)**2
     $                         -pmass(2)**2)/(2d0*energy)
                  p_born(0,2) = energy-p_born(0,1)
                  p_born(1:2,1:2) = 0d0
                  p_born(3,1) = dsqrt(p_born(0,1)**2-pmass(1)**2)
                  p_born(3,2) = -p_born(3,1)
"""+text[end:])


def angular_map(folder):
    """Change variables only in native massive final-state integrations.

    z = (1 - cos(theta))/2 in [c,1]. At the maximum possible quark
    energy, the characteristic mass scale in z is m_j^2 / s.
    Sample log(z + m_j^2/s) uniformly and keep the full Jacobian.
    Leave the diagnostic fixed-energy sequence unchanged.
    """
    path=folder/'SubProcesses/genps_fks.f'
    text=path.read_text()
    start=text.index("      subroutine generate_momenta_massive_final")
    end=text.index("\n      end\n",start)
    section=text[start:end]
    edits=[
        ("      parameter (stiny=1d-6)",
         """      double precision zoffset,zspan,zplus
      parameter (stiny=1d-6)"""),
        ("         y_ij_fks = -2d0*(cctiny+(1-cctiny)*x(2)**2)+1d0",
         """         if (softtest) then
            y_ij_fks = -2d0*(cctiny+(1-cctiny)*x(2)**2)+1d0
         else
            zoffset=(m_j_fks/sqrtshat)**2
            zspan=log((1d0+zoffset)/(cctiny+zoffset))
            zplus=(cctiny+zoffset)*exp(zspan*x(2))
            y_ij_fks=1d0-2d0*(zplus-zoffset)
         endif"""),
        ("      xjac=xjac*2d0*x(2)*2d0",
         """      if (softtest) then
         xjac=xjac*2d0*x(2)*2d0
      else
         xjac=xjac*2d0*zspan*zplus
      endif""")]
    for old,new in edits:
        mg.check(section.count(old)==1,'Unexpected massive angular map')
        section=section.replace(old,new)
    path.write_text(text[:start]+section+text[end:])


def external_pole(i):
    return f"""      RATIO=PK(0)/PQ(0)
      DS=RATIO*(M{i}**2+SUM((PQ(1:3)-PK(1:3)/RATIO)**2))
"""


def stable_radiation(folder, *, emitters=2, incoming=False, matrix=1, multiplicity=1):
    """Only external massive fermions with outgoing massless radiation.

    Keep all generated helicity numerators. Evaluate the external pole
    using the shell identities before subtracting any large squares.
    """
    sub,=(folder/'SubProcesses').glob('P0_*')
    path=sub/f'matrix_{matrix}.f'
    text=path.read_text()
    mg.check(not path.is_symlink(),'Expected a private real matrix')
    # Record external wave functions. A recycled slot ceases to be external.
    ext={}
    targets=set()
    legs=set()
    external_pairs=[]
    lines=[]
    for line in text.splitlines(keepends=True):
        wave=re.fullmatch(r'      CALL ([IOV])XXXXX\(P\(0,(\d+)\),(\w+),NHEL\(\d+\),([+-])1\*IC\(\d+\),W\(1,(\d+)\)\)\n',line)
        call=re.fullmatch(r'      CALL (FFV1_([12]))\(W\(1,(\d+)\),W\(1,(\d+)\),\w+,(\w+),\w+,W\(1,\d+\)\)\n',line)
        dest=re.search(r',W\(1,(\d+)\)\)\s*$',line)
        if call and call[3] in ext and call[4] in ext:
            f,k=ext[call[3]],ext[call[4]]
            out = f[1]+f[4] in ('O+','I-')
            initial = incoming and f[1]+f[4] in ('I+','O-')
            if ((out or initial) and k[1]+k[4]=='V+' and k[3]=='ZERO'
                and f[3]==call[5] and f[3]!='ZERO'):
                targets.add(call[2])
                legs.add(f[2])
                external_pairs.append((f[2],k[2]))
                line=line.replace('CALL FFV1_', 'CALL EXT_FFV1_').rstrip()[:-1]
                sign = (',1D0' if out else ',-1D0') if incoming else ''
                line+=f',\n     $ P(0,{f[2]}),P(0,{k[2]}){sign})\n'
        if dest:
            ext.pop(dest[1],None)
        if wave:
            ext[wave[5]]=wave
        lines.append(line)
    # Every final photon may be the soft one. With quark beams the
    # radiated gluon can accompany one or two photons in the Born state.
    vectors={k for f,k in external_pairs}
    mg.check(len(legs)==emitters and len(vectors)==multiplicity
             and len(external_pairs)==len(set(external_pairs))==emitters*multiplicity
             and sum('CALL EXT_FFV1_' in l for l in lines)==len(external_pairs),
             f'Expected {emitters} external fermions x {multiplicity} vectors, found {external_pairs}')
    for i in sorted(targets):
        src=(folder/f'Source/DHELAS/FFV1_{i}.f').read_text()
        begin=src.index(f'      SUBROUTINE FFV1_{i}(')
        src=src[begin:].replace('SUBROUTINE FFV1_','SUBROUTINE EXT_FFV1_',1)
        src=src.replace(')\n      IMPLICIT NONE',',PQ,PK)\n      IMPLICIT NONE\n      REAL*8 PQ(0:3),PK(0:3),RATIO,DS',1)
        if incoming:
            src=src.replace('PQ,PK)', 'PQ,PK,DSIGN)').replace('RATIO,DS', 'RATIO,DS,DSIGN')
        start=src.index('      DENOM = COUP/')
        end=src.index(f'      F{i}(5)',start)
        mg.check('REAL*8 PQ' in src and f'M{i} -CI' in src[start:end],'Unexpected ALOHA denominator')
        ds='DSIGN*DS' if incoming else 'DS'
        lines.append('\n'+src[:start]+f"""{external_pole(i)}      DENOM=COUP/({ds}+CI*M{i}*W{i})
"""+src[end:])
    text = ''.join(lines)
    if matrix != 1:
        # Keep the external pole helper local to its radiation channel.
        text = text.replace('EXT_FFV1_', f'EXT{matrix}_FFV1_')
    path.write_text(text)


def ms_model(root,mu):
    src=root/'models/loop_sm'
    dst=src.with_name('loop_yukawa')
    shutil.copytree(src,dst,ignore=shutil.ignore_patterns('*.pkl','*.pyc','__pycache__'))
    path=dst/'CT_parameters.py'
    text=path.read_text()
    for field in 'bt':
        mass='M'+field.upper()
        start=text.index('UV_yuk_'+field+' = CTParameter(')
        end=text.index('texname',start)
        old=(f'cond({mass},0.0,-(1.0/2.0)*((G**2)/(16.0*cmath.pi**2))'
             f'*CF*(-3.0*reglog({mass}**2/MU_R**2)+4.0)*2.0)')
        new=f'3.0*CF*G**2/(16.0*cmath.pi**2)*reglog({mu**2}/MU_R**2)'
        mg.check(text[start:end].count(old)==1,'Unexpected finite Yukawa counterterm')
        text=text[:start]+text[start:end].replace(old,new)+text[end:]
    path.write_text(text)
    return dst.name


def prepare(source,work):
    mg.check('version = 3.8.1' in (source/'VERSION').read_text().splitlines(),'Expected MG 3.8.1')
    mg.check(not work.is_relative_to(source) and (not work.exists() or not any(work.iterdir())),
             'Select a fresh work directory outside MG')
    work.mkdir(parents=True,exist_ok=True)
    os.chdir(work)
    Path('home').mkdir()
    os.environ.update(HOME=str(work/'home'),MAKEFLAGS='-j1',OMP_NUM_THREADS='1',
                      OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    root=Path('MG').resolve()
    shutil.copytree(source,root,symlinks=True,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    for name in ('input/mg5_configuration.txt','vendor/IREGI/src/makefile_ML5_lib','models'):
        path=root/name
        mg.check(path.resolve().is_relative_to(root), 'Expected private MG files: '+name)
    with (root/'input/mg5_configuration.txt').open('a') as f:
        f.write('\nauto_update = 0\nnb_core = 1\nautomatic_html_opening = False\n')
    path=root/'vendor/IREGI/src/makefile_ML5_lib'
    path.write_text(path.read_text().replace('\nFFLAGS=-O -g ', '\nFFLAGS=-O0 '))
    return root


def export(folder,command,model):
    print('Generating',command,'with',model,flush=True)
    Path('export.mg5').write_text(f"""set automatic_html_opening False
set nb_core 1
set run_mode 0
set notification_center False
set auto_update 0
set output_dependencies external
set ninja None
set collier None
import model {model}
generate {command}
output {folder}
quit
""")
    mg.run(['MG/bin/mg5_aMC','-s','export.mg5'],'.',Path('export.log'))
    mg.check((folder/'bin/calculate_xsect').is_file(),'Incomplete NLO export. See export.log')


def qcd_settings(folder,q,field,mu,seed,points):
    mg.settings(folder,seed,points,field=field)
    path=folder/'Cards/param_card.dat'
    mass=mg.MASS[q]
    if mu is not None:
        with (HERE.parent/'yukawa-inputs/crundec.tsv').open() as src:
            inputs,=[r for r in csv.DictReader(src,delimiter='\t') if float(r['scale_GeV'])==mu]
        mass=float(inputs[q+'_GeV'])
    text,n=re.subn(r'(?m)^([ \t]*\d+\s+)\S+(\s+# ym'+field+r'\b[^\n]*)',
                   lambda m:m[1]+f'{mass:.16e}'+m[2],path.read_text())
    mg.check(n==1,'Missing independent running mass entry')
    path.write_text(text)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('madgraph',type=Path)
    p.add_argument('case',choices=[a+b for a in ('hh','Ah') for b in mg.MASS])
    p.add_argument('--ufo',type=Path,help='Unpacked loop_qcd_qed_sm for EW')
    p.add_argument('--work',required=True,type=Path)
    p.add_argument('--order',choices=['QCD','QED'],default='QCD')
    p.add_argument('--seed',type=int,default=97001)
    p.add_argument('--points',type=int,default=65536)
    p.add_argument('--exponent',type=int,choices=(12,13),default=13)
    p.add_argument('--raw-pole',action='store_true',help='Reproduce unstable external pole diagnostics only')
    p.add_argument('--log-angle',action='store_true',help='Resolve the emitter mass scale by a log map')
    p.add_argument('--grid',type=int,default=1024,help='Samples per grid-training iteration')
    p.add_argument('--scale',type=float,choices=(250.,500.,1000.),default=500.)
    p.add_argument('--on-shell',action='store_true',help='Use the original QCD Yukawa counterterm and mass')
    args=p.parse_args()
    if args.on_shell and args.order!='QCD':
        p.error('The EW correction always uses on-shell couplings')
    if args.grid<1 or args.points<1 or args.seed<=0:
        p.error('Supply a positive point count and an explicit positive seed')
    if args.on_shell:
        args.scale=None
    beam,q=args.case[:2],args.case[2]
    folder=Path('ref'+args.case)
    if args.ufo: args.ufo=args.ufo.resolve()
    root=prepare(args.madgraph.resolve(),args.work.resolve())
    if args.order=='QCD':
        model='loop_sm' if args.on_shell else ms_model(root,args.scale)
        field='t' if q in 'uct' else 'b'
    else:
        from ew import prepare_ew,configure_ew
        if args.ufo:
            mg.check(not (root/'models/loop_qcd_qed_sm').is_symlink(),'Expected private EW model')
            shutil.copytree(args.ufo,root/'models/loop_qcd_qed_sm',dirs_exist_ok=True,
                            ignore=shutil.ignore_patterns('__pycache__','*.pyc','*.pkl'))
        model=prepare_ew(root)
        field=q
    cmd=' '.join(beam.lower())+f' > {field} {field}~ QED=2 QCD=0 [{args.order}]'
    export(folder,cmd,model)
    if args.order=='QCD':
        from ew import precision_card
        precision_card(folder)
        qcd_settings(folder,q,field,args.scale,args.seed,args.points)
    else:
        mg.integration_settings(folder,args.seed,args.points)
        configure_ew(folder,q,beam)
        # Combine delta_EW (on shell) with B+delta_QCD (running) exactly once.
        path=folder/'Cards/FKS_params.dat'
        key='#VetoedContributionTypes\n0\n-1'
        text=path.read_text()
        mg.check(text.count(key)==1,'Unexpected contribution filter')
        text=text.replace(key,'#VetoedContributionTypes\n1\n2')
        # Start native adaptive sampling of the expensive virtual at 5%.
        mg.check(text.count('#VirtualFraction\n1.0d0')==1,'Unexpected integration settings')
        path.write_text(text.replace('#VirtualFraction\n1.0d0','#VirtualFraction\n0.05d0'))
    card=folder/'Cards/run_card.dat'
    text,n=re.subn(r'(?im)^[ \t]*1024(\s*=\s*npoints_fo_grid\b)',
                   lambda m:' '+str(args.grid)+m[1],card.read_text())
    mg.check(n==1,'Unexpected grid-training count')
    card.write_text(text)
    shutil.copyfile(HERE/'measurement.f',folder/'Cards/tagged.f')
    massive_checks(folder)
    mg.stable_replay(folder)
    mg.resolve_dead_cone(folder,args.exponent)
    if args.log_angle:
        angular_map(folder)
    if not args.raw_pole:
        stable_radiation(folder)
    mg.check(mg.integrate(folder),'Native integration failed')
    print(next((folder/'Events').glob('run_*/res_1.txt')).read_text(),flush=True)


if __name__=='__main__':
    main()
