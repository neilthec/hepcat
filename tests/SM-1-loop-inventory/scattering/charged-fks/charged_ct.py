"""Independent on-shell Born variations for distinct charged beam species."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from inclusive_ct import line, terms


def shift(beam, field, order, *, identical=False):
    a,b = beam.lower(), field.lower()
    if a not in ('e','m','l') or b not in tuple('emludcstb'):
        raise ValueError('Expected charged fermions and a lepton beam')
    if (a==b)!=identical or (identical and beam!=field):
        raise ValueError('Select identical exchange only for same-charge identical leptons')
    if order not in ('QED','QCD') or (order=='QCD' and b in 'eml'):
        raise ValueError('Unexpected correction order')
    ma,qa,az,(la,ra),da,_ = terms.external_data(a,'ew','physical')
    mb,qb,bz,(lb,rb),db,_ = terms.external_data(
        b,'qcd' if order=='QCD' else 'ew','physical')
    if order=='QCD':
        la=ra=da=de=ds2=dz=dh=dt=dv=pref=terms.ZERO
    else:
        de,ds2,dz,dh,dt,dv,pref = terms.constants()
    # Each field enters twice. The scalar current joins different
    # chiralities and takes half of each external field variation.
    common = da+db-2*dv+(la+ra+lb+rb)/2
    constants = [f'      integer, parameter :: sa={1 if beam==a else -1}',
                 f'      integer, parameter :: sb={1 if field==b else -1}']
    for name,x in dict(ma=ma,mb=mb,qa=qa,qb=qb,mz2=terms.Z,mh2=terms.H,
                       vev=terms.V,gz2=terms.g**2,e2=terms.weak.e**2).items():
        constants.append(line(name,x))
    constants.extend([line('az(2)',tuple(az)),line('bz(2)',tuple(bz))])
    for name,x in dict(la=la,ra=ra,lb=lb,rb=rb,common=common,
                       de=de,ds2=ds2,dz=dz,dh=dh,dt=dt,pref=pref).items():
        constants.append(line(name+'(2)',(x.finite,x.uv+x.ir)))
    declaration = '      real*16 direct,variation(2),transfer\n' if identical else ''
    extra = (HERE/'exchange.f').read_text() if identical else ''
    return ((HERE/'charged.f').read_text().replace('@INPUTS@','\n'.join(constants))
            .replace('@DECLARATIONS@',declaration).replace('@EXCHANGE@',extra)
            .replace('@DIVISOR@','8' if identical else '4'))
