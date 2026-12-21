! Signed projection of a generated MadLoop numerator, no Born interference.
subroutine integrate(n,id,rank,coef,legs,mass2,w,scale,answer)
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer,parameter :: rk=kind(muUV2_cll)
  integer n,id,rank,legs(3)
  real(rk) mass2(3),scale
  complex(rk) w(20,3),coef(0:*),answer(3)
  complex(rk) values(3),table(0:3,0:3,0:3,0:3),uv(0:3,0:3,0:3,0:3)
  complex(rk) p(0:3,2),inv(3),sq(3),q(0:3),x,y
  real(rk) pi
  integer i,j,k,l,status
  logical,save:: first=.true.

  if (n<2.or.n>3.or.rank>3.or.rk/=16) error stop 'expected QP bubble or triangle'
  if(first)then
    call init_cll(3,3,'')
    call SetMode_cll(1)
    call SetReqAcc_cll(1.e-18_rk)
    call SetDeltaUV_cll(0._rk)
    first=.false.
  endif
  pi=acos(-1._rk)
  call SetMuUV2_cll(scale**2)
  call SetMuIR2_cll(scale**2)
  ! Use exactly the denominator order and sign of the CutTools interface.
  ! The external momenta are complex here, with real squared masses.
  sq=cmplx(mass2,kind=rk)
  p(:,1)=-w(1:4,legs(1))
  p(:,2)=p(:,1)-w(1:4,legs(2))
  do i=1,3
    inv(i)=norm(w(1:4,legs(i)))
    if(abs(aimag(inv(i)))>1.e-26_rk) error stop 'unexpected complex transfer'
    do j=1,n
      if(abs(inv(i)-sq(j))<1.e-23_rk) inv(i)=sq(j)
    enddo
  enddo
  if(maxval(abs(p(:,2)-w(1:4,legs(3))))>1.e-25_rk) error stop 'momentum mismatch'

  ! Independent check of the mapping from monomials to Cartesian tensor entries.
  q=cmplx([2._rk,-4._rk,5._rk,3._rk],[1._rk,2._rk,-3._rk,1._rk],kind=rk)
  call mp_ml5_0_eval_poly(coef,rank,-q,x)
  do i=0,3
    do j=0,3
      do k=0,3
        do l=0,3
          table(i,j,k,l)=q(0)**i*q(1)**j*q(2)**k*q(3)**l
        enddo
      enddo
    enddo
  enddo
  y=contract(table)
  if(abs(x-y)>1.e-26_rk*max(1._rk,abs(x))) error stop 'monomial order'

  do i=0,1
    call SetDeltaIR_cll(real(i,rk),0._rk)
    call InitEvent_cll()
    if(n==3)then
      call Cten_cll(table,uv,p,inv,sq,3)
    else
      call Bten_cll(table,uv,p(:,1),inv(1),sq(1),sq(2),3)
    endif
    call GetErrFlag_cll(status)
    if(status/=0) then
      print *, 'COLLIER flag',status,id,real(inv),real(sq)
      error stop
    endif
    if(i==0)then
      values(1)=contract(table)
      values(2)=contract(uv)
    else
      values(3)=contract(table)-values(1)
    endif
  enddo
  values=values/(16*pi*pi)
  answer=answer+values
  write(*,'(a,3i4,6es39.26e3)') 'GROUP',id,n,rank,values
contains
  function norm(v)
    complex(rk) v(0:3),norm
    norm=v(0)**2-sum(v(1:)**2)
  end function
  function contract(t)
    complex(rk),intent(in):: t(0:3,0:3,0:3,0:3)
    complex(rk) contract
    integer a,b,c,d,index(0:3)
    contract=coef(0)*t(0,0,0,0)
    d=1
    if(rank>=1)then
      do a=0,3
        index=0
        index(a)=1
        contract=contract-coef(d)*t(index(0),index(1),index(2),index(3))
        d=d+1
      enddo
    endif
    if(rank>=2)then
      do b=0,3
        do a=0,b
          index=0
          index(a)=1
          index(b)=index(b)+1
          contract=contract+coef(d)*t(index(0),index(1),index(2),index(3))
          d=d+1
        enddo
      enddo
    endif
    if(rank>=3)then
      do c=0,3
        do b=0,c
          do a=0,b
            index=0
            index(a)=1
            index(b)=index(b)+1
            index(c)=index(c)+1
            contract=contract-coef(d)*t(index(0),index(1),index(2),index(3))
            d=d+1
          enddo
        enddo
      enddo
    endif
  end function
end subroutine
