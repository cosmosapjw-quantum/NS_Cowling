! Test bridge only: exercise original SI solver routines and new unit boundaries.
module n01_si_probe
  use iso_c_binding, only: c_int,c_double
  use ns_precision, only: wp
  use ns_physical_constants, only: c_si
  use ns_units
  use ns_status
  use ns_eos_types
  use ns_tov, only: tov_rhs,center_start
  use ns_cowling, only: cowling_rhs_point
  use ns_center_state, only: cowling_center_state
  use ns_surface_residual, only: cowling_surface_residual
  use ns_interface_transfer, only: material_interface_transfer,rapid_interface_transfer
  implicit none
contains
  subroutine n01_convert(op,x,y,code) bind(c)
    integer(c_int), value :: op
    real(c_double), value :: x
    real(c_double), intent(out) :: y
    integer(c_int), intent(out) :: code
    type(status_t) :: st
    select case(op)
    case(1)
      call si_energy_to_geom_km(x,y,st)
    case(2)
      call geom_km_energy_to_si(x,y,st)
    case(3)
      call mev_fm3_to_geom_km(x,y,st)
    case(4)
      call geom_km_to_mev_fm3(x,y,st)
    case(5)
      call kg_to_geom_km(x,y,st)
    case(6)
      call geom_km_to_kg(x,y,st)
    case(7)
      call hz_to_geom_wavenumber(x,y,st)
    case(8)
      call geom_wavenumber_to_hz(x,y,st)
    case(9)
      call nominal_solar_mass_to_kg(x,y,st)
    case(10)
      call kg_to_nominal_solar_mass(x,y,st)
    case default
      call fail_status(st,NS_INVALID_INPUT,'test','unknown operation')
      y=0
    end select
    code=st%code
  end subroutine
  subroutine analytic_eos(p,side,s,st)
    real(wp),intent(in)::p
    integer,intent(in)::side
    type(eos_state_t),intent(out)::s
    type(status_t),intent(out)::st
    real(wp)::rho
    rho=sqrt(p/0.01_wp)
    s=eos_state_t()
    s%pressure_pa=p
    s%energy_j_m3=rho*c_si**2+p
    s%chi=2*p/(s%energy_j_m3+p)
    s%side=side
    s%valid=.true.
    call clear_status(st)
  end subroutine
  subroutine n01_point(r,m,p,omega,phi,lam,w,v,out,code) bind(c)
    real(c_double),value::r,m,p,omega,phi,lam,w,v
    real(c_double),intent(out)::out(7)
    integer(c_int),intent(out)::code
    real(wp)::dy(3),dr(2),q
    type(eos_state_t)::s
    type(status_t)::st
    out=0
    call analytic_eos(p,SIDE_REGULAR,s,st)
    call tov_rhs(analytic_eos,r,[m,p,phi],dy,st)
    if (.not.is_ok(st)) then
      code=st%code
      return
    end if
    call cowling_rhs_point(r,omega,s%chi,phi,lam,dy(3),[w,v],dr,q,st)
    code=st%code
    out=[dy,dr,q,s%chi]
  end subroutine
  subroutine n01_center(pc,r,out,code) bind(c)
    real(c_double),value::pc,r
    real(c_double),intent(out)::out(5)
    integer(c_int),intent(out)::code
    type(status_t)::st
    call center_start(analytic_eos,pc,r,0._wp,out(:3),st)
    if (.not.is_ok(st)) then
      code=st%code
      return
    end if
    call cowling_center_state(2,r,1._wp,out(4),out(5),st)
    code=st%code
  end subroutine
  subroutine n01_surface(r,omega,phi,lam,gp,w,v,out,code) bind(c)
    real(c_double),value::r,omega,phi,lam,gp,w,v
    real(c_double),intent(out)::out(2)
    integer(c_int),intent(out)::code
    type(status_t)::st
    call cowling_surface_residual(r,omega,phi,lam,gp,w,v,out(1),out(2),st)
    code=st%code
  end subroutine
  subroutine n01_jump(op,r,omega,p,ei,eo,phi,lam,gp,w,v,out,code) bind(c)
    integer(c_int),value::op
    real(c_double),value::r,omega,p,ei,eo,phi,lam,gp,w,v
    real(c_double),intent(out)::out(4)
    integer(c_int),intent(out)::code
    type(status_t)::st
    if (op==1) then
      call material_interface_transfer(r,omega,p,ei,eo,phi,lam,gp,w,v, &
        SIDE_INNER,SIDE_OUTER,out(1),out(2),out(3),out(4),st)
    else
      call rapid_interface_transfer(r,omega,p,ei,eo,phi,lam,gp,w,v, &
        SIDE_INNER,SIDE_OUTER,out(1),out(2),out(3),out(4),st)
    end if
    code=st%code
  end subroutine
end module
