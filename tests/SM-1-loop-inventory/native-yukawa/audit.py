"""Audit independent native runs before writing compact, signed results."""
import argparse
import csv
import math
from pathlib import Path
import re
import sys
import tempfile
import shutil

from native import HERE, mg, massive_checks, angular_map, stable_recoil
from run import check


def match(pattern,text):
    m=re.search(pattern,text,flags=re.M|re.I)
    check(m, 'Missing '+pattern)
    return m[1]


def verify_sources(work, sub, exponent, logarithmic, beam_map=None, project_pair=None,
                   stable_soft=None):
    """Reapply exactly the declared changes to the native templates."""
    names=('fks_singular.f','fks_Sij.f','genps_fks.f','check_poles.f')
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        dest=root/'SubProcesses'
        dest.mkdir()
        for name in names:
            shutil.copyfile(work/'MG/Template/NLO/SubProcesses'/name,dest/name)
        massive_checks(root)
        mg.stable_replay(root)
        mg.resolve_dead_cone(root,exponent)
        if 'Rationalized massive recoil boost.' in (sub/'genps_fks.f').read_text():
            stable_recoil(root)
        if logarithmic:
            angular_map(root)
        if project_pair and 'Enforce exact two-body energy and momentum balance.' in (sub/'check_poles.f').read_text():
            project_pair(root)
        if stable_soft and 'function soft_dot(' in (sub/'fks_singular.f').read_text():
            stable_soft(root)
        if beam_map:
            beam_map(root, exponent)
        for name in names:
            check((dest/name).read_bytes()==(sub/name).read_bytes(),'Unexpected changes in '+name)


def audit(work, request=None):
    """With no request, require the original two-tag Yukawa study."""
    folder,=[p for p in work.glob('ref*') if p.is_dir()]
    case=folder.name[3:]
    if request is None:
        beam,q=case[:2],case[2]
    # During generation the private export briefly contains the stock
    # writer. Check the terminal record before inspecting its precision.
    terminal=folder.with_suffix('.xsect.log')
    check(terminal.is_file() and 'Run complete' in terminal.read_text(), 'Incomplete native integration')
    proc,=(folder/'SubProcesses').glob('P0_*')
    writer=(folder/'bin/internal/check_param_card.py').read_text()
    check(writer.count("('%.16e'%float(value))")==2 and "('%e'%float(value))" not in writer,
          'Parameter precision has not been preserved')
    run,=(folder/'Events').glob('run_*')
    banner,=run.glob('*_banner.txt')
    banner=banner.read_text()
    check('VERSION 3.8.1' in banner,'Wrong MadGraph version')
    order=match(r'^generate .* \[(QCD|QED|QED QCD)\]',banner)
    strong=order=='QCD'
    if request is None:
        check(order in ('QCD', 'QED'), 'Unexpected Yukawa order')
        field=('t' if q in 'uct' else 'b') if strong else q
        command = ' '.join(beam.lower())+f' > {field} {field}~ QED=2 QCD=0 [{order}]'
    else:
        command = request.command
        check(request.order == order, 'Wrong correction order')
    check('generate '+command in banner.splitlines(), 'Different subprocess')
    def setting(name):
        return match(r'^\s*(\S+)\s*=\s*'+name+r'\b',banner)
    for k,v in dict(niters_fo=4,niters_fo_grid=3,lpp1=0,lpp2=0,
                    ebeam1=250.,ebeam2=250.,ptj=0.,ptgmin=0.,rphreco=0.,r0gamma=0.,
                    photons_from_lepton=False,fixed_ren_scale=True,fixed_fac_scale=True,
                    fixed_qes_scale=True,mur_ref_fixed=mg.MU,muf_ref_fixed=mg.MU,
                    qes_ref_fixed=mg.MU).items():
        check(setting(k)==str(v),'Wrong card setting '+k)
    sub=folder/'SubProcesses'
    if request is not None:
        request.verify_export(folder, proc, setting)
    else:
        check((folder/'Cards/tagged.f').read_bytes()==(HERE/'measurement.f').read_bytes()
              and 'call amcatnlo_fastjetppgenkt(' in (sub/'dummy_fct.f').read_text().lower(),
              'Wrong cuts')
        matrix=(proc/'matrix_1.f').read_text()
        stable='CALL EXT_FFV1_' in matrix
        if stable:
            check(matrix.count('CALL EXT_FFV1_')==2 and
                  matrix.count('**2+SUM((PQ(1:3)-PK(1:3)/RATIO)**2))')==2,
                  'Missing external emission pole')
        fks=(proc/'fks_info.inc').read_text()
        for axis,legs in [('I',[5,5]),('J',[3,4])]:
            check(list(map(int,match('DATA FKS_'+axis+r'_D\s*/([^/]+)/',fks).split(',')))==legs,
                  'Unexpected singular sectors')
    phase=(sub/'genps_fks.f').read_text().split('      subroutine generate_momenta_massive_final')[1]
    exponent=int(match(r'parameter \(ctiny=5d-(\d+)\)',phase))-1
    check(exponent in ([12,13,14] if request else [12,13]),'Unresolved massive angular region')
    logarithmic='zspan=log(' in phase
    verify_sources(work, sub, exponent, logarithmic, request.beam_map if request else None,
                   getattr(request, 'project_pair', None), getattr(request, 'stable_soft', None))
    soft=(proc/'test_ME.log').read_text()
    poles=(proc/'check_poles.log').read_text()
    check(int(match(r'PASSING THE CHECK\s+(\d+)',poles))==20 and
          int(match(r'FAILING THE CHECK\s+(\d+)',poles))==0 and
          float(match(r'TOLERANCE\s+(\S+)\s*$',poles))<=1.00001e-5,'Pole test failure')
    trials=re.findall(r'Sum of all orders:\s+Soft test\s+(\d+) PASSED\. Fraction of failures: ([0-9.]+)',soft)
    expected = request.sectors if request else 2
    check([s for s,_ in trials]==[str(i+1) for i in range(expected)], 'Soft limit test failure')
    if order=='QED QCD':
        request.verify_soft(soft)
    else:
        check(len(re.findall(r'Split-order\s+2:.*Soft test\s+\d+ PASSED\.',soft))==expected,
              'Split order soft test failure')
    grid,=proc.glob('all_G*/log_MINT0.txt')
    prod,=proc.glob('all_G*/log_MINT1.txt')
    log=prod.read_text()
    for text in (soft,poles,grid.read_text(),log):
        check(not re.search(r'inconsistent shat|no points passed cuts|poles miscancellation|'
                            r'error stop|mass shell violation|\bNaN\b',text,re.I),'Invalid phase space or pole')
    def get(k):
        return float(match(r'^\s*'+re.escape(k)+r'\s+(\S+)',log))
    check(int(match(r'Number of phase-space points per iteration:\s+(\d+)',log))==int(setting('npoints_fo'))
          and len(re.findall(r'------- iteration\s+\d+',log))==4,'Incomplete integration')
    check(int(match(r'with seed\s+(\d+)',log))==int(setting('iseed')),'Wrong production seed')
    check('No PDF is used' in log and ('SPLIT TYPE USED: '+('T T' if order=='QED QCD' else 'T F' if strong else 'F T')) in log,
          'Unexpected PDF or splitting')
    keep_born = request.keep_born if request else strong
    for k,v in [('SelectedContributionTypes','All'),('VetoedContributionTypes','None' if keep_born else '2'),
                ('NHelForMCoverHels','-1'),('MLReductionLib','1')]:
        check(match(k+r'\s*=\s*(\S+)',log)==v,'Wrong contributions or virtual settings: '+k)
    check(get('> IRPoleCheckThreshold      =')<=1.00001e-5,'Relaxed pole test')
    if request:
        request.verify_inputs(work, folder, banner, get)
    else:
        m=get('mdl_M'+field.upper()+' =')
        check(mg.MASS[q]==m and get('mdl_MH =')==125. and
              get('Renormalization scale fixed @')==mg.MU,'Mass or scale mismatch')
        inv=get('aEWM1 =')
        check(math.isclose(inv,4*math.pi/.31333**2,rel_tol=1.e-13),'Incorrect charge')
        if strong:
            alpha=get('alpha_s value used for the virtuals is (for the first PS point):')
            check(math.isclose(alpha,mg.ALPHA_S,rel_tol=1.e-8),'Incorrect strong coupling')
            for particle in 'TZWH':
                check(get('mdl_W'+particle+' =')==0.,'Nonzero width')
            y=get('mdl_ym'+field+' =')
            model=match(r'^import model (\S+)',banner)
            if model=='loop_sm':
                mu=''
                target=m
            else:
                check(model=='loop_yukawa','Unexpected QCD model')
                ufo=(work/'MG/models/loop_yukawa/CT_parameters.py').read_text()
                mu=math.sqrt(float(match(r'3\.0\*CF\*G\*\*2/\(16\.0\*cmath.pi\*\*2\)\*reglog\(([0-9.]+)/MU_R',ufo)))
                with (HERE.parent/'yukawa-inputs/crundec.tsv').open() as f:
                    ref,=[r for r in csv.DictReader(f,delimiter='\t') if float(r['scale_GeV'])==mu]
                target=float(ref[q+'_GeV'])
            check(math.isclose(y,target,rel_tol=1e-13),'Incorrect scalar coupling')
        else:
            alpha=mu=''
            for name,mass in mg.MASS.items():
                token={'u':'up','d':'do'}.get(name,name)
                check(get('mdl_M'+name.upper()+' =')==mass and get('mdl_ym'+token+' =')==mass,
                      'Wrong EW mass or coupling '+name)
            y=get('mdl_ym'+{'u':'up','d':'do'}.get(field,field)+' =')
            check('EWR2-massive' in banner.replace('\\\n','') and 'call os_ew_shift' in (sub/'BinothLHA.f').read_text(),'Missing OS counterterm')
    n=int(get('Total points tried:'))
    rescued=int(get('Unstable PS point (and rescued):'))
    bad=int(get('Exceptional PS point (unstable and not rescued):'))
    check(n>0 and bad==0 and int(get('Stable PS point:'))+rescued==n,'Unresolved virtual')
    rejected=log.count('Not including iteration in results')
    check(rejected<2,'Multiple iterations rejected by MINT')
    lines=(run/'res_1.txt').read_text().strip().splitlines()
    check('Total:' in lines[-3],'Unexpected signed result format')
    value,err=map(float,lines[-1].split()[0:3:2])
    check(math.isfinite(value) and 0<err<math.inf,'Invalid integral')
    if request:
        return dict(process=request.name, order=order, born=keep_born,
                    seed=int(setting('iseed')), points=int(setting('npoints_fo')),
                    grid=int(setting('npoints_fo_grid')), iterations=4, mint_rejected=rejected,
                    angular_exponent=exponent, pole_pass=20, soft_pass=expected,
                    soft_failure_fractions=','.join(s for _,s in trials),
                    madloop_calls=n, rescued=rescued, exceptional=bad,
                    signed_pb=value, error_pb=err)
    return dict(case=case,order=order,pole='stable' if stable else 'original',slot=field,mass=m,yukawa_mass=y,mu_y=mu,
                alpha_s=alpha,inv_alpha=inv,seed=int(setting('iseed')),points=int(setting('npoints_fo')),
                iterations=4,mint_rejected=rejected,angle_map='log' if logarithmic else 'square',
                grid=int(setting('npoints_fo_grid')),angular_exponent=exponent,pole_pass=20,soft_pass=2,
                soft_fail1=trials[0][1],soft_fail2=trials[1][1],madloop_calls=n,
                rescued=rescued,exceptional=bad,signed_pb=value,error_pb=err)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',nargs='+',type=Path)
    args=p.parse_args()
    rows=[audit(root) for root in args.work]
    w=csv.DictWriter(sys.stdout,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
