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
  call Init_cll(7,8,'')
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

! Equal positive internal mass, three lightlike external momenta.
! The caller orders the four simplex labels so the fourth external
! invariant is h. Either t=0, or s+t=h. No Gram matrix is inverted.
function hepcat_collinear_box(s0,t0,h0,m0,mu0,delta,order,chart,perm,table) result(ok) bind(C)
  use iso_c_binding
  implicit none
  integer, parameter :: rk=selected_real_kind(32), nmax=14, depth=72
  real(c_long_double), value :: s0,t0,h0,m0,mu0,delta
  integer(c_int), value :: order,chart
  integer(c_int), intent(in) :: perm(0:3)
  real(c_long_double),intent(out):: table(2,0:2,0:4,0:4,0:4)
  integer(c_int) :: ok
  real(rk) :: s,t,h,m,mu,z(0:3),x,dx,leg,prev,f,up,lo,mid,half,width,pi,factor
  integer :: i,j,k,l,g,a,b,c,e(0:3),n
  complex(rk) :: total(0:2,0:4,0:4,0:4),u,v,q,weight,points(0:3),logs(0:3),prim(0:3,-6:nmax),term
  real(rk) :: fac(0:nmax),Hn(0:nmax)
  real(rk),allocatable :: abscissa(:),weights(:),series(:,:,:,:,:,:)
  real(rk) :: hard
  integer :: last
  m=m0; mu=mu0; s=s0; t=t0; h=h0
  ok=0
  if(m<=0.or.order<4.or.order>64) return
  pi=acos(-1._rk)
  fac(0)=1; Hn(0)=0
  do i=1,nmax
    fac(i)=i*fac(i-1)
    Hn(i)=Hn(i-1)+1._rk/i
  end do
  ! Gauss-Legendre nodes on (-1,1).
  allocate(abscissa(order),weights(order),series(0:depth,0:4,0:2,0:4,0:4,0:4))
  do i=1,order
    x=cos(pi*(i-.25_rk)/(order+.5_rk))
    do k=1,32
      leg=1; prev=0
      do j=1,order
        f=((2*j-1)*x*leg-(j-1)*prev)/j
        prev=leg; leg=f
      end do
      f=order*(prev-x*leg)/(1-x*x)
      dx=leg/f
      x=x-dx
      if(abs(dx)<1.e-31_rk) exit
    end do
    abscissa(i)=x; weights(i)=2/((1-x*x)*f*f)
  end do
  total=0
  ! In chart 1 x0=u, the other three parameters sum to 1-u.
  ! In chart 2 x0+x1=u, x2+x3=1-u. At fixed u the mass
  ! polynomial is affine on a triangle or on a square, respectively.
  z=[0._rk,s,h,0._rk]
  if(chart==2) z=[0._rk,s,t,s+t]
  hard=max(m,maxval(abs(z)))
  width=min(.5_rk,m/hard)
  last=0
  do while(last<4.and.(abs(delta)/m)**(last+1)>1.e-20_rk)
    last=last+1
  end do
  ! Where the interpolation nodes coalesce, integrate powers of
  ! the linear form over the same simplex before doing the u integral.
  do g=0,2
    do c=0,4-2*g
      do b=0,4-2*g-c
        do a=0,4-2*g-c-b
          e(perm)=[0,a,b,c]
          do l=0,last
            series(:,l,g,a,b,c)=coefficients(e,g-l)
            e(2-chart)=e(2-chart)+1; e(3)=e(3)+1
          end do
        end do
      end do
    end do
  end do
  up=.5_rk
  do
    lo=up/2
    if(up<=width) lo=0
    mid=(up+lo)/2;half=(up-lo)/2
    do i=1,order
      x=mid+half*abscissa(i)
      ! Pair u and 1-u. Im[u(1-u)]>0 implements the -i0 prescription.
      u=cmplx(x,x*(1-2*x),rk)
      v=1-u; q=u*v
      weight=half*weights(i)*cmplx(1._rk,1-4*x,rk)
      points=m-q*z
      ! Derivatives of d^k [log(d/mu^2)-H_k]/k! lower k by one.
      ! k=-1 gives 1/d, k=-2 gives -1/d^2.
      logs=log(points/(mu*mu))
      prim(:,-1)=1/points; prim(:,-2)=-prim(:,-1)**2
      do k=3,6
        prim(:,-k)=-(k-1)*prim(:,1-k)/points
      end do
      do j=0,3
        term=1
        do k=0,nmax
          prim(j,k)=term*(logs(j)-Hn(k))
          term=term*points(j)/(k+1)
        end do
      end do
      do g=0,2
        do c=0,4-2*g
          do b=0,4-2*g-c
            do a=0,4-2*g-c-b
              e(perm)=[0,a,b,c]
              ! A small departure introduces -delta*x_i*x_j in
              ! the polynomial. Differentiate the same primitive and
              ! retain both extra powers for every term of the series.
              factor=1
              do l=0,last
                if(chart==1) then
                  j=e(0); k=e(1)+e(2)+e(3)+2
                else
                  j=e(0)+e(1)+1; k=e(2)+e(3)+1
                end if
                if(abs(q)*hard<m*.45_rk) then
                  term=series(depth,l,g,a,b,c)
                  do n=depth-1,0,-1
                    term=series(n,l,g,a,b,c)+term*(q*(hard/m))
                  end do
                else if(chart==1) then
                  term=tri(e,g-l)
                else
                  term=rect(e,g-l)
                end if
                total(g,a,b,c)=total(g,a,b,c)+weight*(u**j*v**k+u**k*v**j)*factor*term
                e(2-chart)=e(2-chart)+1; e(3)=e(3)+1
                factor=-factor*delta/(l+1)
              end do
            end do
          end do
        end do
      end do
    end do
    if(lo==0)exit
    up=lo
  end do
  do g=0,2
    do c=0,4-2*g
      do b=0,4-2*g-c
        do a=0,4-2*g-c-b
          term=-(-1)**(a+b+c)*total(g,a,b,c)/2**g
          table(:,g,a,b,c)=[real(term,rk),aimag(term)]
        end do
      end do
    end do
  end do
  ok=1
contains
  function coefficients(p,r) result(co)
    integer,intent(in)::p(0:3),r
    integer:: ii,jj,pp,ll
    real(rk):: co(0:depth),dx(0:depth),dy(0:depth),normal
    dx(0)=1;dy(0)=1
    if(chart==1) then
      pp=p(1)+p(2)+p(3)+2
      normal=fac(p(1))*fac(p(2))*fac(p(3))/fac(pp)
      do ii=1,depth
        dx(ii)=dx(ii-1)*(s/hard)*(p(2)+ii)/ii
        dy(ii)=dy(ii-1)*(h/hard)*(p(3)+ii)/ii
      end do
    else
      pp=p(0)+p(1)+1;ll=p(2)+p(3)+1
      normal=product(fac(p))/(fac(pp)*fac(ll))
      do ii=1,depth
        dx(ii)=dx(ii-1)*(s/hard)*(p(0)+ii)/(ii*(pp+ii))
        dy(ii)=dy(ii-1)*(t/hard)*(p(3)+ii)/(ii*(ll+ii))
      end do
    end if
    do ii=0,depth
      co(ii)=normal*dot_product(dx(0:ii),dy(ii:0:-1))
      normal=normal*(ii+1)
      if(chart==1) normal=normal/(pp+ii+1)
    end do
    if(r==2) then
      co(0)=co(0)*log(m/(mu*mu))
      do jj=1,depth
        co(jj)=-co(jj)/jj
      end do
    else
      normal=((-1._rk)**(1-r))*fac(1-r)/m**(2-r)
      do jj=0,depth
        co(jj)=co(jj)*normal
        normal=normal*(jj+2-r)/(jj+1)
      end do
    end if
  end function
  function tri(p,r) result(val)
    integer,intent(in)::p(0:3),r
    integer:: ii,jj,j0,k0,seq(0:nmax),nn
    complex(rk)::val,d(0:nmax)
    ! Combine equal nodes, including the case h=0.
    nn=p(1)+p(2)+p(3)+2
    seq(0:p(1))=0
    seq(p(1)+1:p(1)+p(3)+1)=2
    seq(p(1)+p(3)+2:nn)=1
    if(h==s) seq(p(1)+1:nn)=1
    if(h==0) seq(0:p(1)+p(3)+1)=0
    if(s==0) then
      seq(0:p(1)+p(2)+1)=0
      seq(p(1)+p(2)+2:nn)=merge(2,0,h/=0)
    end if
    do ii=0,nn
      d(ii)=prim(seq(ii),nn+r-2)
    end do
    do jj=1,nn
      do ii=0,nn-jj
        j0=seq(ii); k0=seq(ii+jj)
        if(j0==k0) then
           d(ii)=prim(j0,nn+r-2-jj)/fac(jj)
        else
           d(ii)=(d(ii+1)-d(ii))/(q*(z(j0)-z(k0)))
        end if
      end do
    end do
    val=d(0)*fac(p(1))*fac(p(2))*fac(p(3))
  end function
  function rect(p,r) result(val)
    integer,intent(in)::p(0:3),r
    integer:: ii,jj,j0,k0,nx,ny,n0,nn,kk
    complex(rk)::val,d(0:nmax),part(0:1,0:nmax)
    nx=p(0)+p(1)+1; ny=p(2)+p(3)+1; nn=nx+ny
    ! The divided difference in x at either end of y and all its
    ! required derivatives. Node 1 is x=1, node 2 is y=1.
    do kk=0,1
      do n0=0,p(2+kk)
        do ii=0,nx
          j0=2*kk+merge(1,0,ii>p(1))
          d(ii)=prim(j0,nn+r-2-n0)
        end do
        do jj=1,nx
          do ii=0,nx-jj
            if(ii<=p(1).and.ii+jj>p(1)) then
              d(ii)=(d(ii+1)-d(ii))/(-q*s)
            else
              j0=2*kk+merge(1,0,ii>p(1))
              d(ii)=prim(j0,nn+r-2-n0-jj)/fac(jj)
            end if
          end do
        end do
        part(kk,n0)=d(0)/fac(n0)
      end do
    end do
    do ii=0,ny
      d(ii)=part(merge(1,0,ii>p(2)),0)
    end do
    do jj=1,ny
      do ii=0,ny-jj
        if(ii<=p(2).and.ii+jj>p(2)) then
          d(ii)=(d(ii+1)-d(ii))/(-q*t)
        else
          d(ii)=part(merge(1,0,ii>p(2)),jj)
        end if
      end do
    end do
    val=d(0)*product(fac(p))
  end function
end function
