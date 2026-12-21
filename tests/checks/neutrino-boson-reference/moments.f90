! Open chains with a fermion and a vector, scalar or mixed boson line.
! COLLIER was initialized through rank four by the shared box wrapper.
function moments(legs,shift,inv,sq,table) result(status) bind(C)
  use iso_c_binding
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  integer(c_int), value :: legs
  real(c_double), intent(in) :: shift(0:3,legs-1),inv(legs*(legs-1)/2),sq(legs)
  complex(c_double_complex), intent(out) :: table(0:4,0:4,0:4,2)
  complex(rk) :: val(0:3,0:3,0:3,0:3),uv(0:3,0:3,0:3,0:3)
  integer(c_int) :: i,j,k,n(4),status
  call InitEvent_cll()
  select case(legs)
  case(2)
    call Bten_cll(val,uv,cmplx(shift,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),3)
  case(3)
    call Cten_cll(val,uv,cmplx(shift,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),3)
  case(4)
    call Dten_cll(val,uv,cmplx(shift,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),3)
  case default
    status=-998
    return
  end select
  call GetErrFlag_cll(status)
  do k=0,4
    do j=0,4
      do i=0,4
        n=0
        if(i>0) n(i)=n(i)+1
        if(j>0) n(j)=n(j)+1
        if(k>0) n(k)=n(k)+1
        table(i,j,k,1)=cmplx(uv(n(1),n(2),n(3),n(4)),kind=c_double)
        table(i,j,k,2)=cmplx(val(n(1),n(2),n(3),n(4)),kind=c_double)
      end do
    end do
  end do
end function
