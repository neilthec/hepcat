#!/usr/bin/env python3
"""Phase volume and recoil checks for the fixed-energy massive ISR map."""
from math import pi
from pathlib import Path
import subprocess
import tempfile

from numpy.polynomial.legendre import leggauss
from mpmath import mp

from ew_isr import SOFT_DOT


DRIVER = """
program check
  implicit none
  real(8),external :: soft_dot
  real(8) a(0:3),b(0:3),me,u,ref
  integer i
  real(8),parameter :: cs(6)=[0d0,1d-13,1d-12,1d-8,0.1d0,0.8d0]
  real(8) p(0:3,5),m(5),x(2),phi,k(0:3),xmax,xnorm,xi,y,xhat,w,jac
  real(8) xifix,yfix,r,s,ms,pborn(0:3,5),xi0
  common/cxiyfix/xifix,yfix
  logical softtest,colltest,ok
  common/sctests/softtest,colltest
  integer ios,j
  me=5d-4
  a=[250d0,0d0,0d0,sqrt(250d0**2-me**2)]
  if(soft_dot(a,a,me,me)/=me**2)error stop 'Electron self-term'
  do i=1,size(cs)
    u=cs(i)
    b=[50d0,100d0*sqrt(u*(1-u)),0d0,50d0*(1-2*u)]
    ref=b(0)*(me**2/(a(0)+a(3))+2*u*a(3))
    if(abs(soft_dot(a,b,me,0d0)/ref-1)>1d-12)error stop 'Collinear soft term'
    if(abs(soft_dot(b,a,0d0,me)/ref-1)>1d-12)error stop 'Collinear soft reverse'
  enddo
  xifix=-2d0
  yfix=-2d0
  softtest=.false.
  colltest=.false.
  do
    read(*,*,iostat=ios) j,s,m(1:4),x,phi
    if(ios.lt.0)exit
    if(ios.gt.0)error stop 'Input read failure'
    m(5)=0d0
    ms=sqrt(s)
    p=0d0
    p(0,1)=(s+m(1)**2-m(2)**2)/(2d0*ms)
    p(0,2)=ms-p(0,1)
    p(3,1)=sqrt(p(0,1)**2-m(1)**2)
    p(3,2)=-p(3,1)
    p(0,3)=(s+m(3)**2-m(4)**2)/(2d0*ms)
    p(0,4)=ms-p(0,3)
    r=sqrt(p(0,3)**2-m(3)**2)
    p(1:3,3)=[0.6d0*r,0d0,0.8d0*r]
    p(1:3,4)=-p(1:3,3)
    pborn=p
    w=1d0
    jac=1d0
    call generate_fixed_initial(-100,5,j,s,phi,p,x,m,k,xmax,xnorm,xi,y,xhat,w,jac,ok)
    if(.not.ok)error stop 'Failed real event'
    if(any(p(:,1:2)/=pborn(:,1:2)))error stop 'Changed beams'
    if(any(abs(sum(p(:,1:2),dim=2)-sum(p(:,3:5),dim=2))>1d-12*ms))error stop 'Momentum'
    if(any(abs(p(0,:)**2-sum(p(1:3,:)**2,dim=1)-m**2)>1d-12*s))error stop 'Shell'
    if(abs(p(3,5)*(3-2*j)-p(0,5)*y)>1d-12*ms)error stop 'Angle'
    if(abs(xi-xhat*xnorm)>1d-12.or.xmax/=xnorm)error stop 'Energy fraction'
    write(*,*) xi,y,w*jac*xnorm*xi
    xi0=xhat
    w=1d0
    jac=1d0
    p=pborn
    call generate_fixed_initial(0,5,j,s,phi,p,x,m,k,xmax,xnorm,xi,y,xhat,w,jac,ok)
    if(.not.ok.or.xi/=0d0.or.xhat/=xi0.or.any(p/=pborn))error stop 'Counterevent'
    if(abs(w-s/(4d0*acos(-1d0))**3)>1d-13*s)error stop 'Soft normalization'
  enddo
end program
"""


def check(exe, j, masses):
    s=500.**2
    plus=(masses[2]+masses[3])**2
    minus=(masses[2]-masses[3])**2
    beta=lambda q: mp.sqrt((1-plus/q)*(1-minus/q))
    # Integrate ds34 times the two physical two-body volumes divided by
    # the incident Born phase volume and 2 pi. No FKS mapping is used.
    cut=5e-14
    with mp.workdps(30):
        low=mp.mpf(plus)
        high=s-(s-low)*mp.mpf('1e-6')
        reference=float((1-cut)*mp.quad(lambda q:(1-q/s)*beta(q),
                            [low,high])/(16*mp.pi**2*beta(s)))
    # Resolve both the massive threshold and the logarithmic angular map.
    eta,weights=leggauss(160)
    cos,ang=leggauss(28)
    data=[]
    coeff=[]
    for t,wt in zip(eta,weights):
        for z,wz in zip(cos,ang):
            x1=1-((t+1)/2)**2
            x2=(1+z)/2
            data.append(' '.join(map(str,[j,s,*masses,x1,x2,.372])))
            coeff.append(pi*wt*wz*(1+t)/2)
    output=subprocess.check_output([exe],text=True,input='\n'.join(data)+'\n')
    vals=[tuple(map(float,row.split())) for row in output.splitlines()]
    if len(vals)!=len(coeff):
        raise ValueError('Incomplete phase-space scan')
    volume=sum(c*v[2] for c,v in zip(coeff,vals))
    error=abs(volume/reference-1)
    if error>2e-8:
        raise ValueError((j,masses,volume,reference,error))
    return len(vals),error


def main():
    src=Path(__file__).with_name('ew-isr.f').read_text().replace('@CTINY@','5d-14')
    with tempfile.TemporaryDirectory() as work:
        path=Path(work)
        (path/'isr.f').write_text(src+SOFT_DOT)
        (path/'check.f90').write_text(DRIVER)
        exe=path/'check'
        subprocess.run(['gfortran','-O2','-fcheck=all','isr.f','check.f90','-o',exe],
                       cwd=path,check=True)
        n=0
        worst=0
        for m in [(.0005,.0005,.105,.105),(80.385,91.292,.00216,.0047),
                  (80.385,0.,172.5,4.2),(80.385,80.385,0.,0.),
                  (80.385,80.385,80.385,80.385)]:
            for j in [1,2]:
                if m[j-1]:
                    count,error=check(exe,j,m)
                    n+=count
                    worst=max(error,worst)
    print(f'{n} real and soft pairs. Maximum relative phase volume difference {worst:.3g}')


if __name__=='__main__':
    main()
