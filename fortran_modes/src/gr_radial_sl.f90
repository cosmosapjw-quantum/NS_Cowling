module gr_radial_sl
  use, intrinsic :: iso_c_binding, only: c_double,c_int
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: gr_radial_rhs, gr_radial_phase_rhs
contains
  subroutine gr_radial_rhs(x,g,l,h,chi,metric,grav,lam,u,d,du,dd,status) bind(c)
    real(c_double),value :: x,g,l,h,chi,metric,grav,lam,u,d
    real(c_double),intent(out) :: du,dd
    integer(c_int),intent(out) :: status
    status=1; du=0; dd=0
    if (.not.all(ieee_is_finite([x,g,l,h,chi,metric,grav,lam,u,d]))) return
    if (x<=0 .or. x>=1 .or. h<=0 .or. chi<=0 .or. chi>1 .or. metric<=0) return
    du=-d/(h*chi)-(2/x-g)*u
    dd=-(l+2*g)*d+h*(grav+lam*metric)*u
    if (all(ieee_is_finite([du,dd]))) status=0
  end subroutine
  subroutine gr_radial_phase_rhs(p,q,w,lam,theta,value,status) bind(c)
    real(c_double),value :: p,q,w,lam,theta
    real(c_double),intent(out) :: value
    integer(c_int),intent(out) :: status
    status=1; value=0
    if (.not.all(ieee_is_finite([p,q,w,lam,theta]))) return
    if (p<=0 .or. w<=0) return
    value=cos(theta)**2/p+(q+lam*w)*sin(theta)**2
    if (ieee_is_finite(value)) status=0
  end subroutine
end module
