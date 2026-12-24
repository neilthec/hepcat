"""Native MadFKS local variation for an incident gluon and quark."""
from pathlib import Path
import shutil
import tempfile

from compton_ct import HERE,fks
import compton_ct
import w_ct
from g_channels import channels
import gluon_beams
import gluon_ct

CASES = tuple(channels())
TASKS = [(legs,order) for legs in CASES for order in ('QCD','QED')]


def source(legs):
    _,x,b,y = legs
    if b.startswith('W'):
        w,v,f,g = w_ct.source(('A',x,b,y))
        return w,'G',f,g
    return 'G',b,x.lower(),x.upper()


def variation(legs,order,first=3):
    if (tuple(legs),order) not in TASKS or first not in (3,4):
        raise ValueError('Expected an incident gluon and quark')
    a,b,q,_ = source(legs)
    base = gluon_ct.routine(q,a+b,order)
    _,x,v,y = legs
    if v.startswith('W'):
        # Unlike W gamma, there is no three-boson exchange. The
        # charged-current ordering keeps the W in tensor slot zero.
        src = w_ct.assemble(base,legs,first,a)
        start = src.index('              if(lo.eq.hi)then')
        end = src.index('              tree=tree+a0*a0',start)
        src = src[:start]+src[end:]
        average = 'factor=1._16/(2*merge(3,nb,lead.eq.1))'
    else:
        src = compton_ct.assemble(base,legs,first)
        start = src.index('              if(na.eq.1.or.nb.eq.3)')
        end = src.index('              tree=tree+a0*a0',start)
        src = src[:start]+src[end:]
        src = src[:src.index('      subroutine scalar_exchange')]
        src += '      end subroutine os_ew_shift'
        average = 'factor=1._16/(2*merge(na,nb,lead.eq.1))'
    # Sum single-generator colors (4) and average initial colors
    # (8 x 3) and spins (2 x 2). Keep the coupling-pole scale term.
    if src.count(average)!=1:
        raise ValueError('Wrong crossing normalization')
    src = src.replace(average,'factor=4._16/(8*3*2*2)')
    start = src.index('      total(1)=total(1)+')
    end = src.index('      ct=real(',start)
    expr = base[base.index('      total(1)=total(1)+'):base.index('      ct=real(')]
    return src[:start]+expr+src[end:]


def configure(folder,legs,order,first):
    ew = fks.ew
    ew._massive.configure_ew(folder,legs[2],legs[0],
                              shift=lambda q,beam:variation(legs,order,first))
    ew.configure_strong(folder)
    path = folder/'SubProcesses/BinothLHA.f'
    key = '      call os_ew_shift(p,qes2,os_tree,os_ct)'
    text = path.read_text()
    if text.count(key)!=1 or float(gluon_ct.op.GS)!=1.117:
        raise ValueError('Unexpected strong coupling convention')
    k = 4 if order=='QCD' else 2
    path.write_text(text.replace(key,key+f"""
      os_tree=os_tree*(g/1.117d0)**2
      os_ct=os_ct*(g/1.117d0)**{k}"""))


def mixed_beams(folder,exponent):
    """Nonprojected ISR for gluon 1, fixed massive recoil for quark 2."""
    path = Path(folder)/'SubProcesses/genps_fks.f'
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        copy = root/'SubProcesses/genps_fks.f'
        copy.parent.mkdir()
        shutil.copyfile(path,copy)
        fks.ew_isr.patch(root,exponent)
        massive = copy.read_text()
    gluon_beams.patch(folder,massive_partner=True)
    text = path.read_text()
    if text.count('use_evpr = j_fks.gt.nincoming')!=1:
        raise ValueError('Missing gluon ISR dispatch')
    text = text.replace('use_evpr = j_fks.gt.nincoming','use_evpr = j_fks.ne.1')
    start = text.index('         call generate_momenta_initial(icountevts,')
    stop = '         if (.not.pass) goto 112'
    end = text.index(stop,start)
    key = '         call generate_fixed_initial(icountevts,'
    begin = massive.index(key)
    begin = massive.rindex('         shat=shat_born',0,begin)
    final = massive.index(stop,begin)
    recoil = massive[massive.index('      subroutine generate_fixed_initial('):]
    path.write_text(text[:start]+massive[begin:final]+text[end:]+'\n'+recoil)
