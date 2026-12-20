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

function moments(shift,inv,sq,table) result(status) bind(C)
  use iso_c_binding
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  real(c_double), intent(in) :: shift(0:3,2),inv(3),sq(3)
  complex(c_double_complex), intent(out) :: table(0:6,0:6,0:6,2)
  complex(rk) :: val(0:6,0:6,0:6,0:6),uv(0:6,0:6,0:6,0:6)
  integer(c_int) :: i,j,k,status
  call InitEvent_cll()
  call Cten_cll(val,uv,cmplx(shift,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),6)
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
