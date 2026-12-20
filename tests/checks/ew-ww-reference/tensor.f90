! Independent Feynman validation only. Cartesian moments, including rank
! three, of the three denominators with shifts (0,-p,-P), P=p+q.
function start(scale2) result(bits) bind(C)
  use iso_c_binding
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  real(c_double), value :: scale2
  integer(c_int) :: bits
  bits=digits(1._rk)
  call Init_cll(3,3,'')
  call SetMode_cll(1)
  call SetReqAcc_cll(1.e-20_rk)
  call SetDeltaUV_cll(0._rk)
  call SetDeltaIR_cll(0._rk,0._rk)
  call SetMuUV2_cll(real(scale2,rk))
  call SetMuIR2_cll(real(scale2,rk))
end function

function triangle(shift,inv,sq,table) result(status) bind(C)
  use iso_c_binding
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  real(c_double), intent(in) :: shift(0:3,2),inv(3),sq(3)
  complex(c_double_complex), intent(out) :: table(0:4,0:4,0:4,2)
  complex(rk) :: val(0:3,0:3,0:3,0:3),uv(0:3,0:3,0:3,0:3)
  integer(c_int) :: i,j,k,n(4),status
  call InitEvent_cll()
  call Cten_cll(val,uv,cmplx(shift,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),3)
  call GetErrFlag_cll(status)
  if (status/=0) return
  do k=0,4
    do j=0,4
      do i=0,4
        n=0
        if (i>0) n(i)=n(i)+1
        if (j>0) n(j)=n(j)+1
        if (k>0) n(k)=n(k)+1
        table(i,j,k,1)=cmplx(uv(n(1),n(2),n(3),n(4)),kind=c_double)
        table(i,j,k,2)=cmplx(val(n(1),n(2),n(3),n(4)),kind=c_double)
      end do
    end do
  end do
end function
