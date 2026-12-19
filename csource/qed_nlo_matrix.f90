! COLLIER tensor integrals for the finite and single-pole projections.
! The C++ caller serializes access to the library's global state.
subroutine hepcat_collier_init() bind(C)
  use collier
  implicit none
  call Init_cll(4,4,'')
  call SwitchOffErrStop_cll()
  call SetMode_cll(1)
  call SetReqAcc_cll(1d-12)
  call SetMuUV2_cll(1d0)
  call SetMuIR2_cll(1d0)
  call SetDeltaUV_cll(0d0)
end subroutine

function hepcat_collier_tensors(n,r,p,s,m,t,d) result(status) bind(C)
  use iso_c_binding
  use collier
  implicit none
  integer(c_int), value :: n,r,d
  integer(c_int) :: status
  complex(c_double_complex) :: p(0:3,n-1),s(n*(n-1)/2),m(0:n-1)
  complex(c_double_complex) :: t(0:r,0:r,0:r,0:r),uv(0:r,0:r,0:r,0:r)
  real(c_double) :: err(0:r)
  call SetDeltaIR_cll(dble(d),0d0)
  call InitEvent_cll()
  call TNten_cll(t,uv,p,s,m,n,r,err)
  call GetErrFlag_cll(status)
  call SetDeltaIR_cll(0d0,0d0)
end function
