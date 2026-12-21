! Cartesian one-loop moments through rank four in binary128.
! Retain both independent IR pole parameters, with subtraction in binary128.
function coefficients(N,P,inv,sq,table) result(status) bind(C)
  use iso_c_binding
  use collier
  use collier_global, only: muUV2_cll
  implicit none
  integer, parameter :: rk = kind(muUV2_cll)
  integer(c_int),value :: N
  real(c_double),intent(in) :: P(0:3,N-1),inv(N*(N-1)/2),sq(N)
  complex(c_double_complex),intent(out) :: table(0:4,0:4,0:4,0:4,4)
  complex(rk) :: val(0:4,0:4,0:4,0:4,0:2),uv(0:4,0:4,0:4,0:4),u(4)
  integer(c_int) :: i,j,k,h,a,s(4),status
  val = 0
  do a=0,2
    call SetDeltaIR_cll(merge(1._rk,0._rk,a==1),merge(1._rk,0._rk,a==2))
    call InitEvent_cll()
    select case(N)
    case(2)
      call Bten_cll(val(:2,:2,:2,:2,a),uv(:2,:2,:2,:2), &
          cmplx(P,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),2)
    case(3)
      call Cten_cll(val(:3,:3,:3,:3,a),uv(:3,:3,:3,:3), &
          cmplx(P,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),3)
    case(4)
      call Dten_cll(val(:,:,:,:,a),uv,cmplx(P,kind=rk),cmplx(inv,kind=rk),cmplx(sq,kind=rk),4)
    case default
      status=-998
      return
    end select
    call GetErrFlag_cll(status)
    if(status/=0) return
  enddo
  call SetDeltaIR_cll(0._rk,0._rk)
  do h=0,4
    do k=0,4
      do j=0,4
        do i=0,4
          s=0
          if(i>0) s(i)=s(i)+1
          if(j>0) s(j)=s(j)+1
          if(k>0) s(k)=s(k)+1
          if(h>0) s(h)=s(h)+1
          u=0
          if(sum(s)<=N) then
            u(1)=uv(s(1),s(2),s(3),s(4))
            u(2:4)=val(s(1),s(2),s(3),s(4),:)
            u(3:4)=u(3:4)-u(2)
          endif
          table(i,j,k,h,:)=cmplx(u,kind=c_double)
        enddo
      enddo
    enddo
  enddo
end function
