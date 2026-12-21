program symmetric
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  real(rk) :: a,s,re,im
  character(len=72) :: line
  complex(rk) :: pole(3),mass(3),value
  integer :: status, count
  real(rk) :: discrepancy, largest
  call Init_cll(3,0,'')
  call SetMode_cll(1)
  call SetReqAcc_cll(1.e-20_rk)
  if (digits(1._rk)/=113) error stop 'Use a binary128 COLLIER library'
  largest=0
  count=0
  read(*,'(A)') line
  do
    read(*,*,iostat=status) a,s,re,im
    if(status.ne.0) exit
    pole=s
    mass=a
    call InitEvent_cll()
    call C0_cll(value,pole,mass)
    call GetErrFlag_cll(status)
    if(status.ne.0) error stop 'Failed scalar triangle'
    if((s>3*a).and.(aimag(value)>=0)) error stop 'Wrong sheet'
    discrepancy=abs(value-cmplx(re,im,kind=rk))/abs(value)
    if(.not.(discrepancy<1.e-19_rk)) error stop 'C0 discrepancy'
    largest=max(largest,discrepancy)
    count=count+1
  end do
  if(count/=17) error stop 'Missing triangle'
  print '(i2,a,es13.5)',count,' scalar triangles, max relative difference ',largest
end program
