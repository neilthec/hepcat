! COLLIER tensor integrals for the finite and single-pole projections.
! The C++ caller serializes access to the library's global state.
! Promote only inside this bridge when linking a binary128 COLLIER.
module hepcat_tensor_precision
  use iso_c_binding, only: c_double
  implicit none
#ifdef HEPCAT_COLLIER_QUAD
  integer, parameter :: rk = selected_real_kind(33,4931)
  real(rk), parameter :: accuracy=1.e-20_rk
#else
  integer, parameter :: rk = c_double
  real(rk), parameter :: accuracy=1.e-12_rk
#endif
end module

subroutine hepcat_collier_init() bind(C)
  use collier
  use hepcat_tensor_precision
  implicit none
  call Init_cll(7,6,'')
  call SwitchOffErrStop_cll()
  call SetMode_cll(1)
  call SetReqAcc_cll(accuracy)
  call SetMuUV2_cll(1._rk)
  call SetMuIR2_cll(1._rk)
  call SetDeltaUV_cll(0._rk)
end subroutine

subroutine hepcat_collier_mode(mode) bind(C)
  use collier
  use iso_c_binding
  implicit none
  integer(c_int), value :: mode
  call SetMode_cll(mode)
end subroutine

function hepcat_collier_tensors(n,r,p,s,m,t,d) result(status) bind(C)
  use iso_c_binding
  use collier
  use hepcat_tensor_precision
  implicit none
  integer(c_int), value :: n,r,d
  integer(c_int) :: status
  complex(c_double_complex) :: p(0:3,n-1),s(n*(n-1)/2),m(0:n-1)
  complex(c_double_complex) :: t(0:r,0:r,0:r,0:r)
  complex(rk) :: uv(0:r,0:r,0:r,0:r)
  real(rk) :: err(0:r)
#ifdef HEPCAT_COLLIER_QUAD
  complex(rk) :: tq(0:r,0:r,0:r,0:r)
#endif
  call SetDeltaIR_cll(real(d,rk),0._rk)
  call InitEvent_cll()
#ifdef HEPCAT_COLLIER_QUAD
  call TNten_cll(tq,uv,cmplx(p,kind=rk),cmplx(s,kind=rk),cmplx(m,kind=rk),n,r,err)
  t=tq
#else
  call TNten_cll(t,uv,p,s,m,n,r,err)
#endif
  call GetErrFlag_cll(status)
  call SetDeltaIR_cll(0._rk,0._rk)
end function

! Scalar masters use the same initialization and precision as tensor integrals.
! All internal masses are equal and positive, so no IR pole is projected.
function hepcat_collier_scalar(n,s,m2,val) result(status) bind(C)
  use iso_c_binding
  use collier
  use hepcat_tensor_precision
  implicit none
  integer(c_int), value :: n
  real(c_long_double), intent(in) :: s(n)
  real(c_long_double), value :: m2
  real(c_long_double), intent(out) :: val(2)
  integer(c_int) :: status
  complex(rk) :: kin(6), masses(0:3), integral
  masses=cmplx(m2,kind=rk)
  kin(1:n)=cmplx(s,kind=rk)
  call SetDeltaIR_cll(0._rk,0._rk)
  call InitEvent_cll()
  if (n==3) then
    call C0_cll(integral,kin(1:3),masses(0:2))
  else
    call D0_cll(integral,kin,masses)
  end if
  call GetErrFlag_cll(status)
  val(1)=real(integral,c_long_double)
  val(2)=real(aimag(integral),c_long_double)
end function
