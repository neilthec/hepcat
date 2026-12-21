! Equal internal masses. Keep the two independent invariant orderings.
program scalar
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  real(rk) :: a,h,s,t
  complex(rk) :: pole(6),mass(4),value,check
  integer :: status,n
  call Init_cll(4,0,'')
  call SetMode_cll(1)
  call SetReqAcc_cll(1.e-20_rk)
  if (digits(1._rk)/=113) error stop 'Use a binary128 COLLIER library'
  do
    read(*,*,iostat=status) n,a,h,s,t
    if(status<0) exit
    if(status>0) error stop 'Malformed scalar argument'
    mass=a
    call InitEvent_cll()
    if(n==3) then
      pole(:3)=[h,h,s]
      call C0_cll(value,pole(:3),mass(:3))
      pole(:3)=[s,h,h]
      call C0_cll(check,pole(:3),mass(:3))
    else if(n==4) then
      pole=[h,h,h,h,s,t]
      call D0_cll(value,pole,mass)
      pole=[h,h,h,h,t,s]
      call D0_cll(check,pole,mass)
    else
      error stop 'Invalid scalar order'
    end if
    call GetErrFlag_cll(status)
    if(status.ne.0) error stop 'Failed scalar integral'
    if(.not.(abs(value-check)<1.e-18_rk*abs(value))) error stop 'Ordering mismatch'
    write(*,'(a,2es45.34e3)') 'RESULT ',value
  end do
end program
