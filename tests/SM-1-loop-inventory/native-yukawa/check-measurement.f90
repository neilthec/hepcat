program check_measurement
  implicit none
  integer :: status(5), pdg(5)
  logical, external :: dummy_cuts
  real(8) :: p(0:4,5),b
  status=[-1,-1,1,1,1]
  pdg=[25,25,2,-2,21]
  b=sqrt(250d0**2-125d0**2)
  p(:,1)=[250d0,0d0,0d0, b,125d0]
  p(:,2)=[250d0,0d0,0d0,-b,125d0]
  call recoil(0d0,0.79d0)
  if (.not.dummy_cuts(p,status,pdg)) error stop 'Born acceptance'
  call recoil(0d0,0.81d0)
  if (dummy_cuts(p,status,pdg)) error stop 'Born rejection'
  pdg(5)=22
  ! Lab and pair-frame angles are on opposite sides of the cut.
  call recoil(10d0,-0.798d0)
  if (.not.dummy_cuts(p,status,pdg)) error stop 'pair frame or veto threshold'
  call recoil(10d0,0.802d0)
  if (dummy_cuts(p,status,pdg)) error stop 'pair frame rejection'
  call recoil(10.01d0,0d0)
  if (dummy_cuts(p,status,pdg)) error stop 'photon veto'
  pdg(5)=21
  call recoil(120d0,0d0)
  if (.not.dummy_cuts(p,status,pdg)) error stop 'resolved third jet'
  p(:,3)=[35d0,35d0,0d0,0d0,0d0]
  p(:,4)=[250d0,-250d0,0d0,0d0,0d0]
  p(:,5)=[215d0,215d0,0d0,0d0,0d0]
  if (.not.dummy_cuts(p,status,pdg)) error stop 'recombination before pT cut'
  p(:,3)=[30d0,30d0,0d0,0d0,0d0]
  p(:,5)=[220d0,220d0,0d0,0d0,0d0]
  if (dummy_cuts(p,status,pdg)) error stop 'transfer on bare tag'
contains
  subroutine recoil(eg,z)
    real(8) :: eg,z,pt,e
    e=500d0-eg
    pt=sqrt((e**2-eg**2)*(1-z**2))/2
    p(:,3)=[(e-eg*z)/2,pt,0d0,(e*z-eg)/2,0d0]
    p(:,4)=[(e+eg*z)/2,-pt,0d0,(-e*z-eg)/2,0d0]
    p(:,5)=[eg,0d0,0d0,eg,0d0]
  end subroutine
end program
