! Only invariant coefficient integrals cross this boundary.
! The SM and QED bridges may initialize COLLIER in either order.
module hepcat_pair_precision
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

subroutine hepcat_pair_init() bind(C)
  use collier
  use hepcat_pair_precision
  implicit none
  call Init_cll(7,6,'')
  call SwitchOffErrStop_cll()
  call SetMode_cll(1)
  call SetReqAcc_cll(accuracy)
  call SetMuUV2_cll(1._rk)
  call SetMuIR2_cll(1._rk)
  call SetDeltaUV_cll(0._rk)
end subroutine

function hepcat_pair_tensor(n,degree,inv,m2,mu2,table,dense) result(status) bind(C)
  use iso_c_binding
  use collier
  use hepcat_pair_precision
  implicit none
  integer(c_int), value :: n,degree,dense
  real(c_long_double), intent(in) :: inv(n*(n-1)/2), m2(n)
  real(c_long_double), value :: mu2
  real(c_long_double), intent(out) :: table(2,4,0:*)
  integer(c_int) :: status
  integer :: mode, error, pass, i, j, at(3)
  real(rk) :: olduv, oldir, duv, dir1, dir2
  real(rk), parameter :: pi=acos(-1._rk), shift=16._rk
  complex(rk) :: s(n*(n-1)/2), masses(0:n-1)
  ! The first tensor index counts contracted pairs. Each other
  ! index counts occurrences of one independent momentum shift.
  complex(rk) :: coeff(0:degree/2,0:degree,0:merge(degree,0,n>=3),0:merge(degree,0,n>=4),0:2)
  complex(rk) :: uv(0:degree/2,0:degree,0:merge(degree,0,n>=3),0:merge(degree,0,n>=4))
  integer :: pairs, a1, a2, a3, width

  s=cmplx(inv,kind=rk)
  masses=cmplx(m2,kind=rk)
  call GetMode_cll(mode)
  call GetMuUV2_cll(olduv)
  call GetMuIR2_cll(oldir)
  call GetDeltaUV_cll(duv)
  call GetDeltaIR_cll(dir1,dir2)

  call SetMode_cll(1)
  call SetMuUV2_cll(real(mu2,rk))
  call SetMuIR2_cll(real(mu2,rk))
  call SetDeltaUV_cll(0._rk)
  status=0
  coeff=0
  uv=0
  do pass=0,2
    call SetDeltaIR_cll(merge(shift,0._rk,pass==1),merge(shift,0._rk,pass==2))
    call InitEvent_cll()
    select case(n)
    case(2)
      call B_cll(coeff(:,:,0,0,pass),uv(:,:,0,0),s,masses,degree)
    case(3)
      call C_cll(coeff(:,:,:,0,pass),uv(:,:,:,0),s,masses,degree)
    case(4)
      call D_cll(coeff(:,:,:,:,pass),uv,s,masses,degree)
    end select
    call GetErrFlag_cll(error)
    status=min(status,error)
  end do

  call SetDeltaIR_cll(dir1,dir2)
  call SetDeltaUV_cll(duv)
  call SetMuIR2_cll(oldir)
  call SetMuUV2_cll(olduv)
  call SetMode_cll(mode)
  if (status/=0) return
  if (dense/=0) then
    width=degree+1
    do a3=0,merge(degree,0,n>=4)
      do a2=0,merge(degree-a3,0,n>=3)
        do a1=0,degree-a3-a2
          do pairs=0,(degree-a1-a2-a3)/2
            call save_entry(pairs+(degree/2+1)*(a1+width*(a2+width*a3)),pairs,a1,a2,a3)
          end do
        end do
      end do
    end do
    return
  end if
  if (degree==3) then
    do i=0,1
      call save_entry(11+i,1,1-i,i,0)
    end do
    do i=0,3
      call save_entry(13+i,0,3-i,i,0)
    end do
  end if
  call save_entry(0,0,0,0,0)
  call save_entry(1,1,0,0,0)
  do i=1,n-1
    at=0
    at(i)=1
    call save_entry(i+1,0,at(1),at(2),at(3))
    do j=1,i
      at(j)=at(j)+1
      call save_entry(4+i*(i-1)/2+j,0,at(1),at(2),at(3))
      at(j)=at(j)-1
    end do
  end do
contains
  subroutine save_entry(slot,m,a,b,c)
    integer, intent(in) :: slot,m,a,b,c
    call save_coeff(slot,uv(m,a,b,c),coeff(m,a,b,c,:))
  end subroutine
  subroutine save_coeff(slot,pole,x)
    integer, intent(in) :: slot
    complex(rk), intent(in) :: pole,x(0:2)
    complex(rk) :: terms(4)
    terms(1)=pole
    terms(2)=(x(2)-x(0))/shift
    terms(3)=(x(1)-x(0))/shift
    ! Gamma(1+eps) Gamma(1-eps) = 1 + eps^2 pi^2/6 + ...
    terms(4)=x(0)+(pi*pi/6)*terms(2)
    table(1,:,slot)=real(terms,c_long_double)
    table(2,:,slot)=real(aimag(terms),c_long_double)
  end subroutine
end function
