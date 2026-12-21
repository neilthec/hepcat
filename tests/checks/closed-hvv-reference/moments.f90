! Cartesian moments of (1,k0,k_parallel,k_perp) through rank six.
function start(scale2) result(bits) bind(C)
  use iso_c_binding
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  real(c_double), value :: scale2
  integer(c_int) :: bits
  bits=digits(1._rk)
  call Init_cll(3,6,'')
  call SetMode_cll(1)
  call SetReqAcc_cll(1.e-20_rk)
  call SetDeltaUV_cll(0._rk)
  call SetDeltaIR_cll(0._rk,0._rk)
  call SetMuUV2_cll(real(scale2,rk))
  call SetMuIR2_cll(real(scale2,rk))
end function

function moments(legs,shift,inv,sq,table) result(status) bind(C)
  use iso_c_binding
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  integer(c_int), value :: legs
  complex(c_double_complex), intent(in) :: shift(0:3,legs-1)
  real(c_double), intent(in) :: inv(legs*(legs-1)/2),sq(legs)
  complex(c_double_complex), intent(out) :: table(0:6,0:6,0:6,2)
  complex(rk) :: val(0:6,0:6,0:6,0:6),uv(0:6,0:6,0:6,0:6)
  integer(c_int) :: i,j,k,status
  call InitEvent_cll()
  select case(legs)
  case(2)
    call Bten_cll(val,uv,cmplx(shift,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),6)
  case(3)
    call Cten_cll(val,uv,cmplx(shift,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),6)
  case default
    status=-998
    return
  end select
  call GetErrFlag_cll(status)
  table=0
  do i=0,6
    do j=0,6-i
      do k=0,6-i-j
        table(k,j,i,1)=cmplx(uv(i,j,k,0),kind=c_double)
        table(k,j,i,2)=cmplx(val(i,j,k,0),kind=c_double)
      end do
    end do
  end do
end function

subroutine pole(scale) bind(C)
  use iso_c_binding
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  real(c_double), value :: scale
  call SetDeltaIR_cll(real(scale,rk),0._rk)
end subroutine
