! N03 test-only adapter: run the actual legacy SI integrate_tov solver.
module n03_si_probe
  use iso_c_binding, only:c_int,c_double
  use ns_precision, only:wp
  use ns_physical_constants, only:c_si
  use ns_status
  use ns_eos_types
  use ns_background_records
  use ns_tov, only:integrate_tov
  implicit none
contains
  subroutine n03_si_star(kind,e0,pc,pcut,r0,rtol,cap,out,count,status) bind(c)
    integer(c_int),value::kind,cap
    real(c_double),value::e0,pc,pcut,r0,rtol
    real(c_double),intent(out)::out(5,cap)
    integer(c_int),intent(out)::count,status
    type(star_options_t)::opt
    type(star_profile_t)::prof
    integer::n
    out=0;count=0;status=1
    opt%r0_m=r0;opt%p_cut_pa=pcut;opt%r_limit_m=1.e6_wp
    opt%eos_id='N03 analytic test-only'
    opt%ode%rtol=rtol;opt%ode%h_initial=.01_wp
    opt%ode%h_min=1.e-17_wp;opt%ode%h_max=.01_wp
    opt%ode%max_steps=50000
    allocate(opt%ode%atol(3));opt%ode%atol=[1.e-7_wp,1.e10_wp,1.e-13_wp]
    call integrate_tov(eos,pc,opt,prof)
    status=prof%status%code
    if(status/=0.or..not.prof%valid)return
    n=size(prof%r_m)
    if(n>cap)then
      status=999;return
    endif
    out(1,:n)=prof%r_m;out(2,:n)=prof%m_kg
    out(3,:n)=prof%p_pa;out(4,:n)=prof%nu;out(5,:n)=prof%energy_j_m3
    count=n
  contains
    subroutine eos(p,side,s,st)
      real(wp),intent(in)::p
      integer,intent(in)::side
      type(eos_state_t),intent(out)::s
      type(status_t),intent(out)::st
      real(wp)::rho
      s=eos_state_t()
      s%pressure_pa=p;s%side=side
      if(kind==1)then
        s%energy_j_m3=e0;s%chi=1.e100_wp
        s%n_b_m3=1._wp;s%mu_j=e0+p ! auxiliary fixture placeholders only
      else if(kind==2)then
        rho=sqrt(p/.01_wp)
        s%energy_j_m3=rho*c_si**2+p
        s%chi=2*p/(s%energy_j_m3+p)
        s%n_b_m3=rho/1.67492749804e-27_wp
        s%mu_j=(s%energy_j_m3+p)/s%n_b_m3
      else
        call fail_status(st,NS_INVALID_INPUT,'test','unknown analytic EOS');return
      endif
      s%valid=.true.
      call clear_status(st)
    end subroutine
  end subroutine
end module
