subroutine select_ir(weight) bind(C)
  use iso_c_binding
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk=kind(muUV2_cll)
  real(c_double), value :: weight
  call SetDeltaIR_cll(real(weight,rk),0._rk)
end subroutine
