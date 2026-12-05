! N02 stateless full cold-source evaluation. All arrays are original admitted
! source-law coefficients, not new EOS interpolants. No saved EOS state.
module compose_eos_source_state
  use iso_c_binding, only:c_double,c_int
  use,intrinsic::ieee_arithmetic,only:ieee_is_finite
  implicit none
  private
  public::source_state_batch,source_density_h,source_validate
  interface
    function expm1(x) bind(c,name="expm1") result(y)
      import c_double
      real(c_double),value::x
      real(c_double)::y
    end function
    function log1p(x) bind(c,name="log1p") result(y)
      import c_double
      real(c_double),value::x
      real(c_double)::y
    end function
    function cpow(x,z) bind(c,name="pow") result(y)
      import c_double
      real(c_double),value::x,z
      real(c_double)::y
    end function
  end interface
contains
  integer function bracket(x,a) result(i)
    real(c_double),intent(in)::x,a(:)
    integer::lo,hi,mid
    lo=1;hi=size(a)
    do while(hi-lo>1)
      mid=(hi+lo)/2
      if(x>=a(mid))then
        lo=mid
      else
        hi=mid
      endif
    enddo
    i=lo
  end function
  ! Hermite P(mu) polynomial; n and dn/dmu are analytic derivatives.
  pure subroutine hermite(l,r,mu,p,n,d)
    real(c_double),intent(in)::l(4),r(4),mu
    real(c_double),intent(out)::p,n,d
    real(c_double)::span,t,dp,a1,a2,a3
    span=r(4)-l(4);t=(mu-l(4))/span
    dp=r(2)-l(2);a1=span*l(1)
    a2=3*dp-2*a1-span*r(1);a3=-2*dp+a1+span*r(1)
    p=l(2)+t*(a1+t*(a2+t*a3))
    n=a1/span+t*(2*a2/span+t*(3*a3/span))
    d=(2*a2/span+t*(6*a3/span))/span
  end subroutine
  ! Stable integrals of phi and t*phi; exponential n/mu connector.
  subroutine bridge_exp(l,r,k,mu,p,n,d)
    real(c_double),intent(in)::l(4),r(4),k,mu
    real(c_double),intent(out)::p,n,d
    real(c_double)::width,t,z,den,rate,f0,f1,s0,s1,term,phi,dphi,yl,dy,y,mm
    integer::i
    width=r(4)-l(4);t=(mu-l(4))/width
    yl=l(1)/l(4);dy=r(1)/r(4)-yl
    z=k*t
    if(k==0)then
      phi=t;dphi=1;f0=t*t/2;f1=t*t*t/3
    else
      den=expm1(k);rate=k/den
      phi=expm1(z)/den;dphi=rate*exp(z)
      if(abs(z)<=.5_c_double)then
        s0=.5_c_double;s1=1._c_double/3;term=1
        do i=1,18
          term=term*z/(i+1);s0=s0+term/(i+2);s1=s1+term/(i+3)
        enddo
        f0=rate*t*t*s0;f1=rate*t*t*t*s1
      else
        f0=(expm1(z)/k-t)/den
        f1=((exp(z)*(z-1)+1)/(k*k)-t*t/2)/den
      endif
    endif
    mm=l(4)+width*t;y=yl+dy*phi
    n=mm*y;d=y+mm*dy*dphi/width
    p=l(2)+width*(yl*(l(4)*t+width*t*t/2)+dy*(l(4)*f0+width*f1))
    if(t==0)then
      n=l(1);p=l(2)
    else if(t==1)then
      n=r(1);p=r(2)
    endif
  end subroutine
  pure logical function same(x,y) result(ok)
    real(c_double),intent(in)::x,y
    ok=abs(x-y)<=128*epsilon(x)*max(abs(x),abs(y),tiny(x))
  end function
  ! Native validation of structural and pointwise admissibility preconditions.
  ! WholeCrustBarotrope admission also checks complete polynomial extrema,
  ! first-law integral and endpoint closure before this ABI.
  subroutine source_validate(no,o,nu,u,s,b,bkind,jump,status) bind(c)
    integer(c_int),value::no,nu,bkind,jump
    real(c_double),intent(in)::o(5,no),u(5,nu),s(5),b(9)
    integer(c_int),intent(out)::status
    integer::i
    real(c_double)::p,n,d,x,lo,hi,delta,g,q,t,z,exprel,ep
    status=1
    if(no<2.or.nu<2.or.jump<0.or.jump>=nu.or.bkind<1.or.bkind>2)return
    if(jump/=0.and.(jump<2.or.jump>nu-2))return
    if(.not.all(ieee_is_finite(o)).or..not.all(ieee_is_finite(u)))return
    if(.not.all(ieee_is_finite(s)).or..not.all(ieee_is_finite(b)))return
    if(any(o<=0).or.any(u<=0).or.any(s<=0).or.any(b(1:8)<=0))return
    if(s(4)<=1.or.s(4)>2.or.abs(b(9))>200)return
    if(any(o(1,2:)<=o(1,:no-1)).or.any(o(2,2:)<=o(2,:no-1)).or.any(o(5,2:)<=o(5,:no-1)))return
    if(any(u(1,2:)<=u(1,:nu-1)))return
    if(b(5)<=b(1).or.b(6)<=b(2).or.b(8)<=b(4))return
    if(bkind==2.and.b(5)/b(8)<b(1)/b(4))return
    ! Redundant wire coordinates must be consistent with immutable state rows.
    if(.not.same(s(2),o(1,1)).or..not.same(s(3),o(2,1)))return
    ep=s(1)*s(2)+s(3)/(s(4)-1)
    if(.not.same(ep,o(1,1)*o(3,1)))return
    if(.not.same(b(1),o(1,no)).or..not.same(b(2),o(2,no)))return
    if(.not.same(b(3),o(1,no)*o(3,no)))return
    if(.not.same(b(5),u(1,1)).or..not.same(b(6),u(2,1)).or..not.same(b(7),u(3,1)))return
    if(.not.same(b(4),(b(2)+b(3))/b(1)).or..not.same(b(8),(b(6)+b(7))/b(5)))return
    do i=1,no
      if(.not.same(o(5,i),o(3,i)+o(2,i)/o(1,i)))return
    enddo
    do i=1,nu
      if(.not.same(u(4,i),(u(2,i)+u(3,i))/u(1,i)))return
      if(jump>0.and.i==jump+1)then
        if(.not.same(u(5,i),u(4,jump)))return
      else
        if(.not.same(u(5,i),u(4,i)))return
      endif
    enddo
    ! The exponential connector is causal when y=n/mu is nondecreasing.
    ! Its endpoint pressure integral was checked in source admission.
    if(bkind==1)then
      call hermite(b(:4),b(5:8),b(4),p,n,d)
      if(n<=0.or.d<=0.or.b(4)*d<n*(1-1.e-10_c_double))return
      call hermite(b(:4),b(5:8),b(8),p,n,d)
      if(n<=0.or.d<=0.or.b(8)*d<n*(1-1.e-10_c_double))return
    endif

    do i=1,no-1
      g=o(4,i);q=o(2,i)/o(1,i)
      x=log(o(1,i+1)/o(1,i));z=(g-1)*x
      if(abs(z)<1.e-5_c_double)then
        exprel=1+z/2+z*z/6+z**3/24+z**4/120
      else
        exprel=expm1(z)/z
      endif
      delta=q*x*exprel
      if(.not.same(o(3,i)+delta,o(3,i+1)))return
      if(.not.same(o(2,i)*exp(g*x),o(2,i+1)))return
      lo=o(4,i)*o(2,i)/(o(1,i)*o(5,i))
      hi=o(4,i)*o(2,i+1)/(o(1,i+1)*o(5,i+1))
      if(min(lo,hi)<=0.or.max(lo,hi)>1+1.e-10_c_double)return
    enddo
    do i=1,nu-1
      if(i==jump)then
        if(abs(u(2,i)-u(2,i+1))>2.e-12_c_double*max(abs(u(2,i)),abs(u(2,i+1))))return
        if(abs(u(4,i)-u(4,i+1))>2.e-12_c_double*max(abs(u(4,i)),abs(u(4,i+1))))return
        if(u(3,i+1)<=u(3,i))return
      else
        if(u(2,i+1)<=u(2,i).or.u(4,i+1)<=u(4,i))return
        ! d is linear, mu*d-n is quadratic with derivative mu*n'';
        ! since mu>0, its extrema lie at the endpoints. Positive d
        ! implies n increases. Energy increases as mu*d.
        call hermite(u(:4,i),u(:4,i+1),u(4,i),p,n,d)
        if(n<=0.or.d<=0.or.u(4,i)*d<n*(1-1.e-10_c_double))return
        call hermite(u(:4,i),u(:4,i+1),u(4,i+1),p,n,d)
        if(n<=0.or.d<=0.or.u(4,i+1)*d<n*(1-1.e-10_c_double))return
      endif
    enddo
    status=0
  end subroutine
  ! output (n,P,epsilon,mu,chi). s=(a,n0,p0,gamma,h_surface_anchor);
  ! o=(n,P,F,gamma,mu); u=(n,P,epsilon,mu,search_mu).
  ! b=(nL,PL,eL,muL,nR,PR,eR,muR,kappa); jump=1-based low row or 0.
  subroutine evaluate(o,u,s,b,bkind,jump,hmax,h,side,out,region,status)
    real(c_double),intent(in)::o(:,:),u(:,:),s(5),b(9),hmax,h
    integer,intent(in)::bkind,jump,side
    real(c_double),intent(out)::out(5)
    integer,intent(out)::region,status
    real(c_double)::mu,n,p,e,chi,g,q,x,d,delta,t,tl,tr,band,ml
    integer::i,row
    out=0;region=0;status=1
    if(.not.ieee_is_finite(h).or..not.ieee_is_finite(hmax))return
    if(h<0.or.h>hmax.or.side<1.or.side>2)return
    mu=s(1)*exp(h)
    if(h<=s(5))then
      region=1;g=s(4)
      q=s(1)*expm1(h)*(g-1)/g
      n=min(s(2),s(2)*cpow(q/(s(3)/s(2)),1/(g-1)))
      p=s(3)*cpow(n/s(2),g)
      q=(s(3)/s(2))*cpow(n/s(2),g-1)
      mu=s(1)+g*q/(g-1)
      e=s(1)*n+p/(g-1);chi=g*q/mu
    else if(h<=log(o(5,size(o,2))/s(1)))then
      region=2;i=bracket(mu,o(5,:));g=o(4,i);q=o(2,i)/o(1,i)
      delta=mu-o(5,i)
      if(abs(g-1)<1.e-10_c_double)then
        x=delta/q
      else
        x=log1p(delta*(g-1)/(g*q))/(g-1)
      endif
      n=o(1,i)*exp(x);p=o(2,i)*exp(g*x)
      e=mu*n-p;chi=g*p/(mu*n)
    else if(h<=log(b(8)/s(1)))then
      region=3;mu=max(b(4),min(b(8),mu))
      if(bkind==1)then
        call hermite(b(:4),b(5:8),mu,p,n,d)
        e=mu*n-p
      else
        call bridge_exp(b(:4),b(5:8),b(9),mu,p,n,d)
        e=mu*n-p
        if(mu==b(4))e=b(3)
        if(mu==b(8))e=b(7)
      endif
      if(d<=0)return
      chi=n/(mu*d)
    else
      region=4
      if(jump>0)then
        tl=log(u(4,jump)/s(1));tr=log(u(4,jump+1)/s(1))
        band=8*epsilon(h)*max(1._c_double,abs(tl))
        if(h>=min(tl,tr)-band.and.h<=max(tl,tr)+band)then
          row=jump
          if(side==2)row=jump+1
          i=jump-1
          if(side==2)i=jump+1
          call hermite(u(:4,i),u(:4,i+1),u(4,row),p,n,d)
          p=u(2,jump);e=u(3,row);ml=u(1,row);mu=(e+p)/ml
          if(d<=0)return
          chi=n/(mu*d);n=ml
          out=[n,p,e,mu,chi]
          if(all(ieee_is_finite(out)).and.minval(out)>0.and.chi<=1+1.e-10_c_double)status=0
          return
        endif
      endif
      i=bracket(mu,u(5,:))
      if(i==jump)return
      mu=max(u(4,i),min(u(4,i+1),mu))
      call hermite(u(:4,i),u(:4,i+1),mu,p,n,d)
      if(d<=0)return
      e=mu*n-p;chi=n/(mu*d)
    endif
    if(.not.all(ieee_is_finite([n,p,e,mu,chi])))return
    if(h==0)then
      out=[0._c_double,0._c_double,0._c_double,s(1),0._c_double];status=0;return
    endif
    if(min(n,p,e,mu,chi)<=0.or.chi>1+1.e-10_c_double)return
    out=[n,p,e,mu,chi];status=0
  end subroutine
  subroutine source_state_batch(no,o,nu,u,s,b,bkind,jump,hmax,nq,h,side,out,regions,status) bind(c)
    integer(c_int),value::no,nu,bkind,jump,nq
    real(c_double),value::hmax
    real(c_double),intent(in)::o(5,no),u(5,nu),s(5),b(9),h(nq)
    integer(c_int),intent(in)::side(nq)
    real(c_double),intent(out)::out(5,nq)
    integer(c_int),intent(out)::regions(nq),status
    integer::i,st
    out=0;regions=0;status=1
    if(nq<1)return
    call source_validate(no,o,nu,u,s,b,bkind,jump,status)
    if(status/=0)return
    status=1
    if(.not.ieee_is_finite(hmax))return
    if(.not.same(hmax,log(u(4,nu)/s(1))))return
    do i=1,nq
      call evaluate(o,u,s,b,bkind,jump,hmax,h(i),side(i),out(:,i),regions(i),st)
      if(st/=0)then
        status=2;out=0;regions=0;return
      endif
    enddo
    status=0
  end subroutine
  subroutine source_density_h(no,o,nu,u,s,b,bkind,jump,hmax,n,h,status) bind(c)
    integer(c_int),value::no,nu,bkind,jump
    real(c_double),value::hmax,n
    real(c_double),intent(in)::o(5,no),u(5,nu),s(5),b(9)
    real(c_double),intent(out)::h
    integer(c_int),intent(out)::status
    real(c_double)::lo,hi,mid,state(5)
    integer::i,st,region,side
    h=0;status=1
    call source_validate(no,o,nu,u,s,b,bkind,jump,st)
    if(st/=0.or..not.ieee_is_finite(n).or..not.ieee_is_finite(hmax))return
    if(.not.same(hmax,log(u(4,nu)/s(1))))return
    if(n<0.or.n>u(1,nu))return
    if(n==0)then
      status=0;return
    endif
    if(n==u(1,nu))then
      h=hmax;status=0;return
    endif
    if(n<=s(2))then
      h=log1p((s(4)/(s(4)-1))*(s(3)/s(2))/s(1)*cpow(n/s(2),s(4)-1))
      if(.not.ieee_is_finite(h).or.h<=0)then
        h=0;return
      endif
      status=0;return
    endif
    lo=0;hi=hmax;side=2
    if(jump>0)then
      if(n>=u(1,jump).and.n<=u(1,jump+1))return
      mid=log(u(4,jump)/s(1))
      if(n<u(1,jump))then
        hi=mid;side=1
      else
        lo=mid
      endif
    endif
    do i=1,100
      mid=lo+(hi-lo)/2
      if(mid==lo.or.mid==hi)exit
      call evaluate(o,u,s,b,bkind,jump,hmax,mid,side,state,region,st)
      if(st/=0)return
      if(state(1)<n)then
        lo=mid
      else
        hi=mid
      endif
    enddo
    h=lo+(hi-lo)/2
    call evaluate(o,u,s,b,bkind,jump,hmax,h,side,state,region,st)
    if(st/=0.or.abs(state(1)-n)>2.e-10_c_double*n)then
      h=0;return
    endif
    status=0
  end subroutine
end module
