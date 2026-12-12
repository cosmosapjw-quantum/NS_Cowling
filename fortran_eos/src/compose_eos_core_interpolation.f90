! One-potential, cold beta-equilibrium interpolation. See docs/production/EOS_INTERPOLATION.md.
module compose_eos_core_interpolation
 use, intrinsic :: iso_fortran_env, only: hp=>real128
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
 use compose_eos_types, only: wp,eos_data_t,eos_pressure,eos_mu_b,eos_energy
 use compose_eos_core_native, only: core_model_bounds,bbb_source_grid,apr_endpoints,core_state_t,leptons
 implicit none
 private
 public :: core_cell,prepare_cell,evaluate_cell,query_core
 type core_cell
  real(hp) :: a,b,m,u,p0,p1,h,d,z,margin=0
  character(24) :: status='UNRESOLVED'
 end type
contains
 subroutine prepare_cell(c,a,b,m,u,p0,p1)
  type(core_cell),intent(out)::c
  real(wp),intent(in)::a,b,m,u,p0,p1
  real(hp)::dp,dx,l,r
  c%status='INVALID_STATE'
  if(.not.all(ieee_is_finite([a,b,m,u,p0,p1])))return
  if(min(a,m,p0)<=0.or.b<=a.or.u<=m.or.p1<=p0)return
  c%a=a;c%b=b;c%m=m;c%u=u;c%p0=p0;c%p1=p1
  if(c%m*c%a<=c%p0.or.c%u*c%b<=c%p1)return
  c%h=c%u-c%m;c%d=c%b-c%a;dp=c%p1-c%p0
  c%status='UNRESOLVED'
  if(min(c%h/c%u,c%d/c%b,dp/c%p1)<128*epsilon(1._wp))return
  ! Accumulate small differences in binary128 on the actual binary64 nodes.
  dx=c%h*(c%u+c%m)/2
  c%status='CAUSAL_AREA'
  if(dp*c%m<c%a*dx.or.dp*c%u>c%b*dx)return
  c%z=6*(dp/c%h-(c%a+c%b)/2)
  l=c%d+c%z;r=c%d-c%z
  c%status='SUSCEPTIBILITY'
  if(min(l,r)<=0)return
  ! d(mu*dn/dmu-n)/dt = -2*mu*z/h. Its minimum is at an endpoint.
  c%margin=min(c%m*l/c%h-c%a,c%u*r/c%h-c%b)
  c%status='CUBIC_CAUSALITY'
  if(c%margin<0)return
  c%status='OK'
 end subroutine

 subroutine evaluate_cell(c,x,axis,y)
  type(core_cell),intent(in)::c
  real(wp),intent(in)::x
  character(*),intent(in)::axis
  real(wp),intent(out)::y(5)
  real(hp)::v,t,n,p,mu,s
  if(c%status/='OK'.or..not.ieee_is_finite(x))error stop 'invalid core evaluation'
  v=x
  select case(axis)
  case('n')
   if(v<c%a.or.v>c%b)error stop 'outside density interval'
   ! Use the conjugate of the quadratic root, including the z=0 limit.
   s=c%d+c%z
   t=2*(v-c%a)/(s+sqrt(s*s-4*c%z*(v-c%a)))
   if(v==c%b)t=1
  case('mu')
   if(v<c%m.or.v>c%u)error stop 'outside chemical potential interval'
   t=(v-c%m)/c%h
  case default
   error stop 'unknown coordinate'
  end select
  mu=c%m+t*c%h
  n=c%a+t*(c%d+c%z*(1-t))
  p=c%p0+c%h*t*(c%a+t*((c%d+c%z)/2-c%z*t/3))
  if(t==1)p=c%p1
  y=real([n,p,mu*n-p,mu,n*c%h/(mu*(c%d+c%z*(1-2*t)))],wp)
 end subroutine

 integer function locate(grid,x,left)result(i)
  real(wp),intent(in)::grid(:),x
  logical,intent(in)::left
  integer::j,k
  i=0
  if(x<grid(1).or.x>grid(size(grid)))return
  i=1;j=size(grid)
  do while(j>i+1)
   k=i+(j-i)/2
   if(grid(k)>x.or.(left.and.grid(k)==x))then
    j=k
   else
    i=k
   endif
  enddo
 end function

 subroutine query_core(eos,model)
  ! Internal transport: one header (axis side count), then one value per line.
  type(eos_data_t),intent(in)::eos
  character(*),intent(in)::model
  type(core_cell),allocatable::cells(:)
  real(wp),allocatable::p(:),mu(:),e(:),grid(:)
  real(wp)::lo,hi,mn,mp,x,y(5),err
  type(core_state_t)::edge0,edge1
  real(wp)::ne,nmu,el,pl
  integer::k,i,j,nq,phase
  character(32)::axis,side
  character(128)::status
  call core_model_bounds(model,lo,hi,mn,mp,status)
  if(status/='ok'.or.eos%n<2)error stop 'unknown or empty core'
  if(eos%mn/=mn.or.eos%mp/=mp.or.eos%il/=1.or.eos%nT/=1.or.eos%nYq/=1.or. &
     eos%temperature_mev/=0.or.eos%charge_fraction_grid/=0.or.eos%nadd/=0)error stop 'wrong core metadata'
  if(.not.all(ieee_is_finite(eos%nb)).or..not.all(ieee_is_finite(eos%q)))error stop 'nonfinite source'
  k=eos%n
  if(any(eos%nb(2:)<=eos%nb(:k-1)).or.eos%nb(1)<lo.or.eos%nb(k)>hi)error stop 'invalid core density grid'
  if(any(eos%q(2,:)/=0).or.any(eos%q(5,:)/=0).or.any(eos%q(6,:)/=eos%q(7,:)))error stop 'not cold beta'
  if(.not.all(eos%yn_present.and.eos%yp_present.and.eos%ye_present.and.eos%ymu_present)) &
   error stop 'missing particle fraction'
  ! A rehashed composition file cannot authorize erasing an APR transition.
  if(model=='APR_APR')then
   call apr_endpoints(edge0,edge1,status)
   if(status/='ok')error stop 'APR phase boundaries unresolved'
   if(edge0%n_b>eos%nb(1).and.edge0%n_b<eos%nb(k).and.all(eos%nb/=edge0%n_b))error stop 'missing lower phase edge'
   if(edge1%n_b>eos%nb(1).and.edge1%n_b<eos%nb(k).and.all(eos%nb/=edge1%n_b))error stop 'missing upper phase edge'
  endif
  ! Leave headroom for powers in the free lepton gas and for Euler products.
  if(maxval(abs(eos%q))>huge(1._wp)**0.125_wp)error stop 'unrepresentable source'
  do i=1,k
   y=[eos%yn(i),eos%yp(i),eos%ye(i),eos%ymu(i),eos%yh(i)]
   if(.not.all(ieee_is_finite(y)))error stop 'nonfinite composition'
   if(minval(y)<0.or.maxval(y)>1.or.y(5)/=0.or.abs(y(1)+y(2)-1)>1.e-10_wp.or. &
      abs(y(2)-y(3)-y(4))>1.e-10_wp)error stop 'invalid core composition'
   call leptons(-eos%q(4,i)*mn,model/='GM_GM1',ne,nmu,el,pl)
   if(max(abs(y(3)-ne/eos%nb(i)),abs(y(4)-nmu/eos%nb(i)))>1.e-10_wp.or. &
      ((nmu>0).neqv.(y(4)>0)))error stop 'core lepton mismatch'
   phase=6
   if(model=='APR_APR')then
    if(eos%nb(i)>edge0%n_b)phase=8
    if(eos%nb(i)>=edge1%n_b)phase=7
   endif
   if(eos%iphase(i)/=phase)error stop 'core phase mismatch'
  enddo
  p=eos_pressure(eos);mu=eos_mu_b(eos);e=eos_energy(eos)
  if(.not.all(ieee_is_finite(p)).or..not.all(ieee_is_finite(mu)).or..not.all(ieee_is_finite(e))) &
   error stop 'unrepresentable core'
  if(any(e<=0).or.any(mu<=0))error stop 'invalid energy'
  err=maxval(abs(e+p-eos%nb*mu)/e)
  if(err>1.e-11_wp)error stop 'source Euler mismatch'
  read(*,*)axis,side,nq
  if(nq<0.or.(side/='left'.and.side/='right'))error stop 'bad query header'
  select case(axis)
  case('mu')
   if(any(mu(2:)<=mu(:k-1)))error stop 'ambiguous chemical potential axis'
   grid=mu
  case('n')
   grid=eos%nb
  case default
   error stop 'bad query coordinate'
  end select
  allocate(cells(k-1))
  write(*,'(a,1x,es26.17e3)')'R',err
  do i=1,k-1
   associate(c=>cells(i),a=>eos%nb(i),b=>eos%nb(i+1))
    call prepare_cell(c,a,b,mu(i),mu(i+1),p(i),p(i+1))
    if(eos%iphase(i)/=eos%iphase(i+1))then
     c%status='PHASE_CHANGE'
    else if((eos%ymu(i)>0).neqv.(eos%ymu(i+1)>0))then
     c%status='MUON_ONSET'
    else if(model=='BBB_BHF2')then
     if(any(a<bbb_source_grid.and.b>bbb_source_grid))c%status='SOURCE_BREAK'
     if(b>0.8_wp)c%status='BEYOND_MICROSCOPIC'
    endif
    write(*,'(a,1x,i0,1x,a,2(1x,i0),5(1x,es26.17e3))')'C',i-1,trim(c%status), &
     eos%iphase(i),eos%iphase(i+1),a,b,mu(i),mu(i+1),real(c%margin,wp)
   end associate
  enddo
  do j=1,nq
   read(*,*)x
   if(.not.ieee_is_finite(x))error stop 'nonfinite query'
   i=locate(grid,x,side=='left')
   if(i==0)then
    write(*,'(a,1x,i0,1x,a)')'E',j-1,'OUTSIDE'
   else if(cells(i)%status/='OK')then
    write(*,'(a,1x,i0,1x,a)')'E',j-1,trim(cells(i)%status)
   else
    call evaluate_cell(cells(i),x,axis,y)
    write(*,'(a,2(1x,i0),5(1x,es26.17e3))')'Q',j-1,i-1,y
   endif
  enddo
 end subroutine
end module
