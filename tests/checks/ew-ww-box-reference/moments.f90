! Independent validation with complete Cartesian moments of triangles
! and boxes. Axes t,x,z span the external momenta. y is transverse.
function start(scale2) result(bits) bind(C)
  use iso_c_binding
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  real(c_double), value :: scale2
  integer(c_int) :: bits
  bits=digits(1._rk)
  call Init_cll(4,7,'')
  call SetMode_cll(1)
  call SetReqAcc_cll(1.e-20_rk)
  call SetDeltaUV_cll(0._rk)
  call SetDeltaIR_cll(0._rk,0._rk)
  call SetMuUV2_cll(real(scale2,rk))
  call SetMuIR2_cll(real(scale2,rk))
end function

function moments(legs,shift,inv,sq,ir,table) result(status) bind(C)
  use iso_c_binding
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  integer(c_int), value :: legs,ir
  real(c_double), intent(in) :: shift(0:3,legs-1),inv(legs*(legs-1)/2),sq(legs)
  complex(c_double_complex), intent(out) :: table(0:7,0:7,0:7,0:7,2)
  complex(rk) :: val(0:7,0:7,0:7,0:7),uv(0:7,0:7,0:7,0:7)
  integer(c_int) :: i,j,k,l,status
  call SetDeltaIR_cll(real(ir,rk),0._rk)
  call InitEvent_cll()
  select case(legs)
  case(3)
    call Cten_cll(val,uv,cmplx(shift,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),7)
  case(4)
    call Dten_cll(val,uv,cmplx(shift,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),7)
  case default
    status=-998
    return
  end select
  call GetErrFlag_cll(status)
  table=0
  do i=0,7
    do j=0,7-i
      do k=0,7-i-j
        do l=0,7-i-j-k
          table(l,k,j,i,1)=cmplx(uv(i,j,l,k),kind=c_double)
          table(l,k,j,i,2)=cmplx(val(i,j,l,k),kind=c_double)
        end do
      end do
    end do
  end do
end function
