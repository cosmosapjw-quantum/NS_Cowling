module gr_zero_frequency
  use, intrinsic :: iso_c_binding, only: c_double,c_int
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: gr_stationary_axial_rhs
contains
  subroutine gr_stationary_axial_rhs(x,r,bb,h,g,om,y,dy,out,status) bind(c)
    real(c_double),value :: x,r,bb,h,g,om,y,dy
    real(c_double),intent(out) :: out(2)
    integer(c_int),intent(out) :: status
    status=1; out=0
    if (.not.all(ieee_is_finite([x,r,bb,h,g,om,y,dy]))) return
    if (x<=0 .or. x>1 .or. r<=0 .or. bb<=0 .or. h<0) return
    out=[dy,-(4/x-g)*dy+16d0*acos(-1d0)*r*r*bb*h*(y-om)]
    if (all(ieee_is_finite(out))) status=0
  end subroutine
end module
