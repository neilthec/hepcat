! Test the native user cut with the same FastJet objects as the MG run.
program check_tags
  implicit none
  integer :: status(5), pdg(5)
  logical, external :: dummy_cuts
  real(8) :: p(0:4,5)
  status=[-1,-1,1,1,1]
  pdg=[22,22,5,-5,21]
  p=0
  p(:,3)=[50d0,40d0,0d0,0d0,30d0]
  p(:,4)=[50d0,-40d0,0d0,0d0,30d0]
  if (.not.dummy_cuts(p,status,pdg)) error stop 'Born threshold'
  p(:,3)=[39d0,36d0,0d0,0d0,15d0]
  if (dummy_cuts(p,status,pdg)) error stop 'under threshold'
  p(:,5)=[5d0,5d0,0d0,0d0,0d0]
  if (.not.dummy_cuts(p,status,pdg)) error stop 'collinear recombination'
  p(:,5)=[100d0,0d0,100d0,0d0,0d0]
  if (dummy_cuts(p,status,pdg)) error stop 'gluon alone is not a tag'
  p(:,3)=[50d0,40d0,0d0,0d0,30d0]
  if (.not.dummy_cuts(p,status,pdg)) error stop 'unrestricted third jet'
  p(:,3)=[125d0,60d0,0d0,108d0,19d0]
  if (dummy_cuts(p,status,pdg)) error stop 'forward tagged jet'
  p(:,3)=p(:,4)
  if (dummy_cuts(p,status,pdg)) error stop 'merged heavy tags'
end program check_tags
