! C18: phasewise, finite-scale-stable Cowling W-shape overlap.
!
! W profiles are compared in dimensionless areal radius within each
! Maxwell phase. This is a descriptive diagnostic, NOT a covariant
! pulsation inner product or an avoided-crossing certification.
! Only the jump between phase 0 and phase 1 may repeat the areal radius.
! No DVODE state, COMMON blocks, saved variables, or Python numerics.
module compose_eos_cowling_mode_overlap
  use iso_c_binding, only:c_int,c_double
  use, intrinsic::ieee_arithmetic, only:ieee_is_finite
  implicit none
  private
  integer,parameter::ngrid=64
  public::cowling_native_mode_shape_overlap,cowling_native_kinetic_pair
contains
  ! u increases monotonically over the fixed integration grid.
  ! For short physical mode profiles, a moving interval cursor avoids
  ! 2*ngrid binary searches per phase. For large arrays, binary lookup
  ! retains logarithmic cost instead of scanning every input interval.
  real(c_double) function interp_scaled(r,w,i0,i1,u,scale,hint) result(y)
    real(c_double),intent(in)::r(:),w(:),u,scale
    integer,intent(in)::i0,i1
    integer,intent(inout)::hint
    real(c_double)::x,t
    integer::lo,hi,mid
    if(u<=0._c_double)then
      y=w(i0)/scale
      return
    endif
    if(u>=1._c_double)then
      y=w(i1)/scale
      return
    endif
    x=r(i0)+u*(r(i1)-r(i0))
    if(i1-i0<=512)then
      lo=hint
      do while(lo<i1-1)
        if(r(lo+1)>=x)exit
        lo=lo+1
      enddo
      hint=lo
      hi=lo+1
    else
      lo=i0;hi=i1
      do while(hi-lo>1)
        mid=(hi+lo)/2
        if(r(mid)<=x)then
          lo=mid
        else
          hi=mid
        endif
      enddo
    endif
    t=(x-r(lo))/(r(hi)-r(lo))
    ! Each endpoint is normalized BEFORE subtraction to avoid overflow.
    y=(w(lo)/scale)*(1._c_double-t)+(w(hi)/scale)*t
  end function

  subroutine one_phase(r1,w1,a,b,r2,w2,c,d,aa,bb,ab,s1,s2)
    real(c_double),intent(in)::r1(:),w1(:),r2(:),w2(:)
    integer,intent(in)::a,b,c,d
    real(c_double),intent(out)::aa,bb,ab,s1,s2
    real(c_double)::u,t,v,weight
    integer::i,k1,k2
    aa=0._c_double;bb=0._c_double;ab=0._c_double
    s1=maxval(abs(w1(a:b)));s2=maxval(abs(w2(c:d)))
    if(s1<=0._c_double.or.s2<=0._c_double)return
    k1=a;k2=c
    do i=0,ngrid
      u=real(i,c_double)/real(ngrid,c_double)
      t=interp_scaled(r1,w1,a,b,u,s1,k1)
      v=interp_scaled(r2,w2,c,d,u,s2,k2)
      weight=1._c_double
      if(i==0.or.i==ngrid)weight=.5_c_double
      aa=aa+weight*t*t
      bb=bb+weight*v*v
      ab=ab+weight*t*v
    enddo
    aa=aa/real(ngrid,c_double)
    bb=bb/real(ngrid,c_double)
    ab=ab/real(ngrid,c_double)
  end subroutine

  ! The two independently integrated shooting legs meet at a single
  ! interior matching radius. This location is sampled twice; the two W
  ! samples can differ slightly although the independent full-state
  ! relative_join_mismatch gate was already checked upstream (<1e-5).
  ! A harmless matched double entry is NOT the Maxwell density jump.
  ! We allow one such point per phase with |Delta W|/max_phase|W|<=1e-5.
  ! This is a separate representation criterion using the locked numeric
  ! magnitude, NOT a substitute for the full-state interface/root gate.
  ! Extra or staircase duplicates remain rejected.
  pure logical function valid_shooting_phase_mesh(r,w,a,b) result(ok)
    real(c_double),intent(in)::r(:),w(:)
    integer,intent(in)::a,b
    real(c_double)::scale
    integer::j,duplicates
    ok=.false.
    if(b-a<2)return
    if(any(r(a+1:b)<r(a:b-1)))return
    scale=maxval(abs(w(a:b)))
    duplicates=0
    do j=a,b-1
      if(r(j)>=r(j+1))then
        duplicates=duplicates+1
        if(duplicates>1)return
        if(scale>0._c_double)then
          if(abs(w(j)/scale-w(j+1)/scale)>1.e-5_c_double)return
        endif
      endif
    enddo
    ok=.true.
  end function valid_shooting_phase_mesh

  subroutine cowling_native_mode_shape_overlap(n1,phase1,r1,w1, &
       n2,phase2,r2,w2,total,inner,outer,status) bind(c)
    integer(c_int),value::n1,n2
    integer(c_int),intent(in)::phase1(n1),phase2(n2)
    real(c_double),intent(in)::r1(n1),w1(n1),r2(n2),w2(n2)
    real(c_double),intent(out)::total,inner,outer
    integer(c_int),intent(out)::status
    integer::m1,m2,p,a,b,c,d
    real(c_double)::aa(2),bb(2),ab(2),s1(2),s2(2),g1,g2
    real(c_double)::q1(2),q2(2),an,bn,cn
    total=0._c_double;inner=0._c_double;outer=0._c_double;status=1
    if(n1<6.or.n2<6.or.n1>100000.or.n2>100000)return
    if(phase1(1)/=0.or.phase2(1)/=0)return
    if(phase1(n1)/=1.or.phase2(n2)/=1)return
    if(any(phase1(2:n1)<phase1(1:n1-1)).or. &
       any(phase2(2:n2)<phase2(1:n2-1)))return
    if(any(phase1<0).or.any(phase1>1).or.any(phase2<0).or.any(phase2>1))return
    if(.not.all(ieee_is_finite(r1)).or..not.all(ieee_is_finite(r2)))return
    if(.not.all(ieee_is_finite(w1)).or..not.all(ieee_is_finite(w2)))return
    if(any(r1<0._c_double).or.any(r2<0._c_double))return
    ! The Maxwell junction may have r_high=r_low. Within each phase,
    ! only a single continuity-matched duplicate shooting point is allowed.
    if(any(r1(2:n1)<r1(1:n1-1)).or.any(r2(2:n2)<r2(1:n2-1)))return
    m1=count(phase1==0_c_int);m2=count(phase2==0_c_int)
    if(m1<3.or.n1-m1<3.or.m2<3.or.n2-m2<3)return
    if(.not.valid_shooting_phase_mesh(r1,w1,1,m1))return
    if(.not.valid_shooting_phase_mesh(r1,w1,m1+1,n1))return
    if(.not.valid_shooting_phase_mesh(r2,w2,1,m2))return
    if(.not.valid_shooting_phase_mesh(r2,w2,m2+1,n2))return
    do p=1,2
      if(p==1)then
        a=1;b=m1;c=1;d=m2
      else
        a=m1+1;b=n1;c=m2+1;d=n2
      endif
      call one_phase(r1,w1,a,b,r2,w2,c,d,aa(p),bb(p),ab(p),s1(p),s2(p))
    enddo
    if(any(aa<=0._c_double).or.any(bb<=0._c_double))then
      status=2;return
    endif
    inner=min(1._c_double,abs(ab(1))/sqrt(aa(1)*bb(1)))
    outer=min(1._c_double,abs(ab(2))/sqrt(aa(2)*bb(2)))
    ! Phase-local scales retain the true global relative phase weighting.
    ! Dividing by global per-star maxima avoids overflow/underflow even
    ! when the two physical W profiles have vastly different amplitudes.
    g1=maxval(s1);g2=maxval(s2)
    q1=s1/g1;q2=s2/g2
    an=sum(aa*q1*q1);bn=sum(bb*q2*q2)
    cn=sum(ab*q1*q2)
    if(an<=0._c_double.or.bn<=0._c_double)then
      status=2;inner=0._c_double;outer=0._c_double;return
    endif
    total=min(1._c_double,abs(cn)/sqrt(an*bn))
    if(.not.all(ieee_is_finite([inner,outer,total])))then
      inner=0._c_double;outer=0._c_double;total=0._c_double
      status=3;return
    endif
    status=0
  end subroutine
  ! Physical same-mesh product (grid=0), or diagnostic linear-radius
  ! phase transport of the kinetic half-density (grid>=16). The latter
  ! compares different backgrounds in a declared coordinate chart, not
  ! eigenfunctions of one Hermitian operator.
  subroutine cowling_native_kinetic_pair(n1,p1,r1,w1,v1,h1, &
      n2,p2,r2,w2,v2,h2,nph,ell,grid,out,status) bind(c)
    use compose_eos_cowling_mode_nodes,only:cowling_native_phase_signature
    integer(c_int),value::n1,n2,nph,ell,grid
    integer(c_int),intent(in)::p1(n1),p2(n2)
    real(c_double),intent(in)::r1(n1),w1(n1),v1(n1),h1(n1),r2(n2),w2(n2),v2(n2),h2(n2)
    real(c_double),intent(out)::out(15)
    integer(c_int),intent(out)::status
    real(c_double),allocatable::q1(:,:),q2(:,:)
    real(c_double)::s1,s2,aa(2),bb(2),cc(2),pa(2),pb(2),x(2),y(2),z(2),t(2)
    real(c_double)::d,u,weight,len1,len2,l,ka,kb,an,bn,cn,la,lb,ls
    integer::i,j,p,a,b,c,e,k1,k2
    integer(c_int)::nw(2),nv(2),st
    out=0;status=1
    if(ell<2.or.ell>20.or.nph<1.or.nph>2.or.n1<3.or.n2<3.or.n1>100000.or.n2>100000)return
    if(grid/=0.and.(grid<16.or.grid>4096))return
    call cowling_native_phase_signature(n1,p1,r1,w1,v1,nph,1.e-9_c_double,nw,nv,st)
    if(st/=0)return
    call cowling_native_phase_signature(n2,p2,r2,w2,v2,nph,1.e-9_c_double,nw,nv,st)
    if(st/=0)return
    if(.not.all(ieee_is_finite(h1)).or..not.all(ieee_is_finite(h2)).or.any(h1<=0).or.any(h2<=0))return
    if(grid==0)then
      if(n1/=n2)return
      if(any(p1/=p2).or.any(r1/=r2).or.any(h1/=h2))return
    endif
    allocate(q1(2,n1),q2(2,n2))
    l=sqrt(real(ell*(ell+1),c_double))
    q1(1,:)=sqrt(h1)*(w1/r1);q1(2,:)=sqrt(h1)*(l*v1)
    q2(1,:)=sqrt(h2)*(w2/r2);q2(2,:)=sqrt(h2)*(l*v2)
    if(.not.all(ieee_is_finite(q1)).or..not.all(ieee_is_finite(q2)))return
    s1=maxval(abs(q1));s2=maxval(abs(q2))
    if(min(s1,s2)<=0)return
    q1=q1/s1;q2=q2/s2
    aa=0;bb=0;cc=0;pa=0;pb=0
    a=1;c=1
    do p=1,nph
      b=a+count(p1==p-1)-1;e=c+count(p2==p-1)-1
      len1=r1(b)-r1(a);len2=r2(e)-r2(c)
      do i=a,b-1
        d=.5_c_double*(r1(i+1)-r1(i))
        pa(p)=pa(p)+d*(sum(q1(:,i)**2)+sum(q1(:,i+1)**2))
      enddo
      do i=c,e-1
        d=.5_c_double*(r2(i+1)-r2(i))
        pb(p)=pb(p)+d*(sum(q2(:,i)**2)+sum(q2(:,i+1)**2))
      enddo
      if(grid==0)then
        aa(p)=pa(p);bb(p)=pb(p)
        do i=a,b-1
          d=.5_c_double*(r1(i+1)-r1(i))
          cc(p)=cc(p)+d*(dot_product(q1(:,i),q2(:,i))+dot_product(q1(:,i+1),q2(:,i+1)))
        enddo
      else
        do i=0,grid
          u=real(i,c_double)/real(grid,c_double)
          weight=1._c_double/real(grid,c_double)
          if(i==0.or.i==grid)weight=.5_c_double*weight
          do j=1,2
            ! Use existing phase-local interpolator. Restart its cursor
            ! for each component; the interpolation never crosses a jump.
            k1=a;k2=c
            x(j)=sqrt(len1)*interp_scaled(r1,q1(j,:),a,b,u,1._c_double,k1)
            y(j)=sqrt(len2)*interp_scaled(r2,q2(j,:),c,e,u,1._c_double,k2)
          enddo
          aa(p)=aa(p)+weight*sum(x*x)
          bb(p)=bb(p)+weight*sum(y*y)
          cc(p)=cc(p)+weight*dot_product(x,y)
        enddo
      endif
      if(min(pa(p),pb(p),aa(p),bb(p))<=0)return
      a=b+1;c=e+1
    enddo
    ka=sum(pa);kb=sum(pb);an=sum(aa);bn=sum(bb);cn=sum(cc)
    if(.not.all(ieee_is_finite([ka,kb,an,bn,cn,aa,bb,cc])))return
    ls=log(tiny(1._c_double))
    la=log(ka)+2*log(s1);lb=log(kb)+2*log(s2)
    if(min(la,lb)<ls.or.max(la,lb)>log(huge(1._c_double)))return
    out(1)=exp(la);out(2)=exp(lb)
    out(3)=cn/sqrt(an)/sqrt(bn)
    do p=1,nph
      out(3+p)=cc(p)/sqrt(aa(p))/sqrt(bb(p))
    enddo
    out(6:7)=pa/ka;out(8:9)=pb/kb
    la=log(an)+2*log(s1);lb=log(bn)+2*log(s2)
    if(min(la,lb)<ls.or.max(la,lb)>log(huge(1._c_double)))then
      out=0;return
    endif
    out(10)=exp(la);out(11)=exp(lb)
    out(12:13)=aa/an;out(14:15)=bb/bn
    if(.not.all(ieee_is_finite(out)).or.any(abs(out(3:5))>1+128*epsilon(1._c_double)))then
      out=0;return
    endif
    out(3:5)=min(1._c_double,max(-1._c_double,out(3:5)))
    status=0
  end subroutine
end module compose_eos_cowling_mode_overlap
