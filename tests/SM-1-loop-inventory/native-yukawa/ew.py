"""Massive on-shell EW inputs for a private native MadFKS export.

Keep the UFO trees, loop integrands and rational terms. Replace the stock
light-mass UV model by the independent pole/Thomson prescription tested
in neutral-charged-madloop. There is no HEPCAT amplitude in the reference.
"""
from pathlib import Path
import re
import shutil
import sys

HERE=Path(__file__).resolve().parent

def precision_card(folder):
    """Keep the input precision when MadFKS generates its double-precision include."""
    path=folder/'bin/internal/check_param_card.py'
    old="('%e'%float(value))"
    new="('%.16e'%float(value))"
    s=path.read_text()
    if s.count(old)==2:
        path.write_text(s.replace(old,new))
    elif old in s or s.count(new)!=2:
        raise ValueError("Unexpected parameter writer in "+str(path))


def independent_inputs():
    sys.path.insert(0,str(HERE.parents[1]/'checks/neutrino-boson-madloop'))
    import pair_terms
    from currents import physical
    return pair_terms,physical


def prepare_ew(mg):
    _,physical=independent_inputs()
    src=mg/'models/loop_qcd_qed_sm'
    dst=mg/'models/EWR2'
    dst.mkdir()
    for f in src.glob('*.py'):
        shutil.copyfile(f,dst/f.name)
    for key,end in [('particles','# Wavefunction renormalization'),
                    ('CT_parameters','# UV vertices'),('CT_vertices','# UV vertices'),
                    ('CT_couplings','# UV couplings')]:
        p=dst/(key+'.py')
        t=p.read_text()
        p.write_text(t[:t.index(end)])
    card=(src/'restrict_with_b_mass_no_widths.dat').read_text()
    card=physical.set_card(card,physical.inputs())
    (dst/'restrict_massive.dat').write_text(card)
    return dst.name+'-massive'


def routine(q,beam):
    terms,_=independent_inputs()
    if beam not in ('hh','Ah') or q not in 'udscbt':
        raise ValueError('Expect hh or Ah into one massive quark pair')
    m,Q,A,(zl,zr),dm,_=terms.external_data(q,'ew','physical')
    _,dh,dt,dv,_,_,_,waveh,za=terms.varied_inputs('ew')
    mp=terms.mp
    def scalar(x):
        return mp.nstr(mp.re(x),30,strip_zeros=False)+'_16'
    def line(name,x):
        if type(x)==tuple:
            return (f'      real*16, parameter :: {name}=(/\n'
                    f'     & {scalar(x[0])},\n     & {scalar(x[1])} /)')
        return f'      real*16, parameter :: {name}=\n     & {scalar(x)}'
    decl=[f"      integer, parameter :: photon={int(beam=='Ah')}"]
    for name,x in dict(m=m,ma2=terms.H if beam=='hh' else 0,mz2=terms.Z,mh2=terms.H,
                       vev=terms.V,gweak=terms.g,eq=terms.weak.e*Q,
                       qsw2=Q*terms.weak.sw**2).items():
        decl.append(line(name,x))
    decl.append(line('az(0:1)',tuple(A)))
    for name,x in dict(zl=zl,zr=zr,dm=dm,dh=dh,dt=dt,dv=dv,waveh=waveh,za=za).items():
        decl.append(line(name+'(2)',(x.finite,x.uv+x.ir)))
    return (HERE/'ew-ct.f').read_text().replace('@INPUTS@','\n'.join(decl))


def resolve_threshold(source):
    """Keep every model-1 mass distinct from zero in the scalar integrals.

    CutTools initializes OneLOop with a 1e-6 threshold. At that setting
    m_e^2 = 2.5e-7 is treated as zero even when the UFO uses a massive
    electron. Set the threshold after initialization on both call paths.
    """
    for first in ('getaloop', 'get_mp_aloop'):
        key = '   if (nprop.ge.1) call '+first+'\n'
        if source.count(key) != 1:
            raise ValueError('Unexpected scalar integral entry '+first)
        source = source.replace(key, '   call olo_onshell(1d-9)\n'+key)
    return source


def shell(folder,sub):
    # As in charged-decay-madloop, restore on-shell arguments in CutTools
    # before the scalar integrals are evaluated. Link the private object
    # before libcts instead of modifying the installed library.
    cts=Path('MG/vendor/CutTools').resolve()
    source=(cts/'src/cts/cts_loopfunctions.f90').read_text()
    start=source.index('  subroutine get_mp_bloop')
    _,physical=independent_inputs()
    cfg=physical.inputs()
    masses=sorted({0.,*(cfg[x]**2 for x in 'Me MM MTA MU MD MS MC MB MT MW MZ MH'.split())})
    if any(b-a<=2.e-9 for a,b in zip(masses,masses[1:])):
        raise ValueError('Overlapping shell windows')
    def restore(match):
        var=match[1]
        return '\n'.join([match[0]]+[
            f'    if (abs({var}-{m}_16)<1.e-9_16) {var}=real({m}_8,16)' for m in masses])
    code,n=re.subn(r'call contr\(.*?,(k\d+)\)',restore,source[start:])
    if n!=10:
        raise ValueError('Unexpected CutTools shell layout')
    (sub/'ewshell.f90').write_text(resolve_threshold(source[:start]+code))
    make=folder/'SubProcesses/makefile_fks_dir'
    t=make.read_text()
    for name in ['MINTFO','POLES']:
        old=name+'= $(RUN)'
        if t.count(old)!=1:
            raise ValueError('Unexpected native link flags')
        t=t.replace(old,old+' ewshell.o')
    t+=f'\newshell.o: ewshell.f90\n\t$(FC) -fPIC -O2 -I{cts}/includects -c $<\n'
    make.write_text(t)


def setup_madloop(folder, orders=1):
    precision_card(folder)
    _,physical=independent_inputs()
    cfg=physical.inputs()
    card=folder/'Cards/param_card.dat'
    # The restriction removed widths and CKM angles. Keep all charged
    # fermions with their masses and original Yukawas in EW.
    values={k:v for k,v in cfg.items() if k not in ('epsUV','epsIR','MU_R')}
    card.write_text(physical.set_card(card.read_text(),values))
    ml=folder/'Cards/MadLoopParams.dat'
    text=ml.read_text()
    for key,val in dict(MLReductionLib=1,CTModeInit=1,CTModeRun=-1,
                        HelicityFilterLevel=0,UseLoopFilter='.FALSE.',
                        ImprovePSPoint=1,UseQPIntegrandForCutTools='.TRUE.').items():
        text,n=re.subn(r'(?m)^#'+key+r'\n.*$',f'#{key}\n{val}',text)
        if n!=1:
            raise ValueError('Missing '+key)
    ml.write_text(text)
    sub,=(folder/'SubProcesses').glob('P0_*')
    virt,=sub.glob('V0_*')
    if (f'NSQUAREDSO={orders})' not in (virt/'nsquaredSO.inc').read_text() or
        'PARAMETER(NF=0D0)' not in (sub/'coupl.inc').read_text() or
        'PARAMETER(NL=0D0)' not in (sub/'coupl.inc').read_text()):
        raise ValueError(f'Require {orders} orders and no massless charged species')
    shell(folder,sub)


def configure_ew(folder,q,beam,shift=routine):
    setup_madloop(folder)
    path=folder/'SubProcesses/BinothLHA.f'
    text=path.read_text()
    old='      double precision p(0:3,nexternal-1)\n'
    if text.count(old)!=1 or text.count('      if(cs_run) then')!=1:
        raise ValueError('Unexpected Binoth interface')
    text=text.replace(old,old+'      double precision os_ct(2),os_tree\n')
    marker='      if(cs_run) then'
    text=text.replace(marker,"""c     Add only the independently derived local interference, before
c     MadFKS compares its own IR poles to the renormalized MadLoop ones.
      if (nsqso.ne.1.or.(mc_hel.ne.0.and..not.firsttime))
     $ error stop 'EW spin sum'
      call os_ew_shift(p,qes2,os_tree,os_ct)
      if (abs(os_tree-born_wgt).gt.1d-6*os_tree) then
         print *, 'EW tree mismatch',os_tree,born_wgt,p
         error stop 'EW Born'
      endif
      virt_wgt=virt_wgt+os_ct(1)
      single=single+os_ct(2)
      iamp=orders_to_amp_split_pos(nlo_orders)
      amp_split_finite_ML(iamp)=amp_split_finite_ML(iamp)+os_ct(1)
      amp_split_poles_ML(iamp,1)=amp_split_poles_ML(iamp,1)
     &                           +os_ct(2)
"""+marker)
    path.write_text(text+'\n'+shift(q,beam))
