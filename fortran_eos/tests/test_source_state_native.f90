! Standalone N02 source kernel test, no DVODE/BLAS/Python.
program test_source_state_native
  use iso_c_binding, only:c_double,c_int
  use,intrinsic::ieee_arithmetic,only:ieee_value,ieee_quiet_nan
  use compose_eos_source_state
  use compose_eos_source_sampling
  implicit none
  real(c_double)::o(5,2),u(5,2),s(5),b(9),h(5),v(5,5),bad(5,2)
  real(c_double)::cuts(5),grid(512),hs(512),rho,p,eps,mu,hh,yl,dy,ml,mr,nr,pr,m2,n2,p2
  integer(c_int)::st,regions(5),side(5),count,i
  ! Exact common law P=n^2, eps=2n+n^2, mu=2+2n, chi=n/(n+1).
  ! Surface, outer power law, lower cubic P(mu), upper cubic P(mu).
  s=[2._c_double,1._c_double,1._c_double,2._c_double,log(2._c_double)]
  o(:,1)=[1._c_double,1._c_double,3._c_double,2._c_double,4._c_double]
  o(:,2)=[2._c_double,4._c_double,4._c_double,2._c_double,6._c_double]
  b=[2._c_double,4._c_double,8._c_double,6._c_double, &
     3._c_double,9._c_double,15._c_double,8._c_double,0._c_double]
  u(:,1)=[3._c_double,9._c_double,15._c_double,8._c_double,8._c_double]
  u(:,2)=[4._c_double,16._c_double,24._c_double,10._c_double,10._c_double]
  call source_validate(2,o,2,u,s,b,1,0,st)
  if(st/=0)stop 1
  h=[0._c_double,log(1.5_c_double),log(2.5_c_double),log(3.5_c_double),log(4.5_c_double)]
  side=2
  call source_state_batch(2,o,2,u,s,b,1,0,log(5._c_double),5,h,side,v,regions,st)
  if(st/=0)stop 2
  if(any(regions/=[1,1,2,3,4]))stop 3
  do i=1,5
    mu=2*exp(h(i));rho=(mu-2)/2;p=rho*rho;eps=2*rho+p
    if(maxval(abs(v(:,i)-[rho,p,eps,mu,rho/(rho+1)]))>1.e-12_c_double)stop 4
  enddo
  call source_density_h(2,o,2,u,s,b,1,0,log(5._c_double),3.5_c_double,hh,st)
  if(st/=0.or.abs(hh-log(4.5_c_double))>1.e-14_c_double)stop 5
  bad=o;bad(1,2)=bad(1,1)
  call source_validate(2,bad,2,u,s,b,1,0,st)
  if(st==0)stop 6
  h(1)=ieee_value(0._c_double,ieee_quiet_nan)
  call source_state_batch(2,o,2,u,s,b,1,0,log(5._c_double),5,h,side,v,regions,st)
  if(st==0.or.any(v/=0).or.any(regions/=0))stop 7
  cuts=[0._c_double,log(2._c_double),log(3._c_double),log(4._c_double),log(5._c_double)]
  ! No extras, explicit distinct endpoints; output capacity sufficient.
  call source_phase_grid(log(5._c_double),0._c_double,log(5._c_double),0._c_double, &
       5,cuts,129,0,512,grid,hs,count,st)
  if(st/=0.or.count<129.or.hs(1)/=log(5._c_double).or.hs(count)/=0)stop 8
  if(any(grid(2:count)<=grid(:count-1)))stop 9
  ! Exact gamma=1 outer interval plus kappa=0 causal connector.
  ml=4+log(2._c_double)
  o(:,1)=[1._c_double,1._c_double,3._c_double,1._c_double,4._c_double]
  o(:,2)=[2._c_double,2._c_double,3+log(2._c_double),1._c_double,ml]
  mr=ml+1;yl=2/ml;dy=.125_c_double
  nr=mr*(yl+dy)
  pr=2+yl*(ml+.5_c_double)+dy*(ml/2+1._c_double/3)
  b=[2._c_double,2._c_double,2*ml-2,ml,nr,pr,mr*nr-pr,mr,0._c_double]
  m2=mr+1;n2=(yl+dy)*m2;p2=pr+(yl+dy)*(m2*m2-mr*mr)/2
  u(:,1)=[nr,pr,mr*nr-pr,mr,mr]
  u(:,2)=[n2,p2,m2*n2-p2,m2,m2]
  h=log((4+log(1.5_c_double))/2)
  call source_state_batch(2,o,2,u,s,b,2,0,log(m2/2),5,h,side,v,regions,st)
  if(st/=0.or.any(regions/=2))stop 10
  mu=4+log(1.5_c_double);rho=1.5_c_double
  if(maxval(abs(v(:,1)-[rho,rho,mu*rho-rho,mu,1/mu]))>1.e-12_c_double)stop 11
  mu=ml+.5_c_double;h=log(mu/2)
  call source_state_batch(2,o,2,u,s,b,2,0,log(m2/2),5,h,side,v,regions,st)
  if(st/=0.or.any(regions/=3))stop 12
  rho=mu*(yl+dy/2);p=2+yl*(ml/2+.125_c_double)+dy*(ml/8+1._c_double/24)
  if(maxval(abs(v(:,1)-[rho,p,mu*rho-p,mu,rho/(mu*(yl+dy/2+mu*dy))]))>1.e-12_c_double)stop 13
  print *, "N02 standalone analytic state and grid PASS (including gamma=1 and kappa=0)", count
end program
