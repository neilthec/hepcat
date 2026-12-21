subroutine project_tensor(num,scale,n,rank,shift,m2,res,stable)
  use collier
  use collier_global,only: muUV2_cll
  implicit none
  integer,parameter:: rk=kind(muUV2_cll)
  external num
  integer n,rank
  real(8) scale,shift(0:3,0:n-1)
  complex(8) m2(0:n-1),res(3)
  logical stable
  logical,save:: first=.true.
  complex(rk):: table(0:2,0:2,0:2,0:2,0:1),uv(0:2,0:2,0:2,0:2)
  complex(rk):: p(0:3,2),inv(3),sq(3),q(0:3),unit(0:3,0:3)
  complex(rk):: c0,plus,minus,a(0:3),b(0:3,0:3),test,expect,full(0:1),pole
  real(rk):: bound
  integer i,j,l,status
  if (n/=3.or.rank>2.or.rk/=16) error stop 'expected a QP triangle'
  stable=.true.
  if(first)then
    call Init_cll(3,2,'')
    call SetMode_cll(1)
    call SetReqAcc_cll(1.e-16_rk)
    call SetDeltaUV_cll(0._rk)
    first=.false.
  endif
  call SetMuUV2_cll(real(scale,rk)**2)
  call SetMuIR2_cll(real(scale,rk)**2)
  ! Evaluate the same multiple-precision routine passed to CutTools.
  q=0
  call num(q,c0)
  unit=0
  do i=0,3
    unit(i,i)=1
    call num(unit(:,i),plus)
    call num(-unit(:,i),minus)
    a(i)=(plus-minus)/2
    b(i,i)=(plus+minus)/2-c0
    do j=0,i-1
      call num(unit(:,i)+unit(:,j),plus)
      b(i,j)=plus-c0-a(i)-a(j)-b(i,i)-b(j,j)
    enddo
  enddo
  ! Check the quadratic interpolation away from its sample points.
  q=[0.2_rk,-0.4_rk,0.5_rk,0.3_rk]
  call num(q,test)
  expect=c0+sum(a*q)
  bound=abs(c0)+sum(abs(a))
  do i=0,3
    do j=0,i
      expect=expect+b(i,j)*q(i)*q(j)
      bound=bound+abs(b(i,j))
    enddo
  enddo
  if(abs(test-expect)>1.e-24_rk*bound) error stop 'numerator reconstruction'
  p=cmplx(shift(:,1:2),kind=rk)
  sq=cmplx(m2,kind=rk)
  inv=[norm(p(:,1)),norm(p(:,2)-p(:,1)),norm(p(:,2))]
  if (abs(real(inv(1))-real(inv(2)))>1.e-8_rk.or.real(inv(3))>=0) then
    print *, 'bad virtuality', inv
    error stop
  endif
  ! The massless line may be a neutrino. Enforce the external mass
  ! only on a photon or gluon between two identical on-shell fermions.
  if(real(sq(2))==0.and.sq(1)==sq(3).and.abs(real(inv(1))-real(sq(3)))<1.e-8_rk) then
    inv(1:2)=sq(3)
  endif
  do l=0,1
    call SetDeltaIR_cll(real(l,rk),0._rk)
    call InitEvent_cll()
    call Cten_cll(table(:,:,:,:,l),uv,p,inv,sq,2)
    call GetErrFlag_cll(status)
    if(status/=0) then
      print *, 'COLLIER flag',status,real(inv),real(sq)
      error stop
    endif
    full(l)=contract(table(:,:,:,:,l))
  enddo
  ! Return combined UV and IR single pole in the convention of MadLoop.
  pole=contract(uv)+(full(1)-full(0))
  res=[full(0),pole,cmplx(0,kind=rk)]
contains
  function norm(v)
    complex(rk) v(0:3),norm
    norm=v(0)**2-sum(v(1:)**2)
  end function
  function contract(t)
    complex(rk),intent(in):: t(0:2,0:2,0:2,0:2)
    complex(rk) contract
    integer v(0:3),k,r
    contract=c0*t(0,0,0,0)
    do k=0,3
      v=0
      v(k)=1
      contract=contract+a(k)*t(v(0),v(1),v(2),v(3))
      do r=0,k
        v(r)=v(r)+1
        contract=contract+b(k,r)*t(v(0),v(1),v(2),v(3))
        v(r)=v(r)-1
      enddo
    enddo
  end function
end subroutine
