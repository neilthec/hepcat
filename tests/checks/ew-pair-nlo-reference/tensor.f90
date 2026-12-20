! Feynman reference only. Return Cartesian moments with the UV pole,
! the IR pole and the finite part in separate slots.
function start(scale2) result(bits) bind(C)
  use iso_c_binding
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  real(c_double), value :: scale2
  integer(c_int) :: bits
  bits=digits(1._rk)
  call Init_cll(4,2,'')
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
  real(c_double), intent(in) :: shift(0:3,legs-1),inv(legs*(legs-1)/2),sq(legs)
  complex(c_double_complex), intent(out) :: table(0:4,0:4,3)
  complex(rk) :: val(0:2,0:2,0:2,0:2,0:2),uv(0:2,0:2,0:2,0:2)
  integer(c_int) :: i,j,n(4),status,pass
  do pass=0,2
    call SetDeltaIR_cll(merge(1._rk,0._rk,pass==1),merge(1._rk,0._rk,pass==2))
    call InitEvent_cll()
    select case(legs)
    case(3)
      call Cten_cll(val(:,:,:,:,pass),uv,cmplx(shift,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),2)
    case(4)
      call Dten_cll(val(:,:,:,:,pass),uv,cmplx(shift,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),2)
    case default
      status=-998
      return
    end select
    call GetErrFlag_cll(status)
    if (status/=0) return
  end do
  call SetDeltaIR_cll(0._rk,0._rk)
  do j=0,4
    do i=0,4
      n=0
      if(i>0) n(i)=n(i)+1
      if(j>0) n(j)=n(j)+1
      ! The slice is indexed from one in this association.
      associate(coeff=>val(n(1),n(2),n(3),n(4),:))
        if (abs(coeff(3)-coeff(1))>1.e-25_rk*max(1._rk,abs(coeff(1)))) status=-999
        table(i,j,1)=cmplx(uv(n(1),n(2),n(3),n(4)),kind=c_double)
        table(i,j,2)=cmplx(coeff(2)-coeff(1),kind=c_double)
        table(i,j,3)=cmplx(coeff(1),kind=c_double)
      end associate
    end do
  end do
end function
