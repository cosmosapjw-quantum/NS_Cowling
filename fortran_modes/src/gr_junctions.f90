module gr_junctions
  use, intrinsic :: iso_c_binding, only: c_int,c_double
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: gr_ideal_junction
contains
  subroutine gr_ideal_junction(kind,d,t,dp_in,dp_out,shear,status) bind(c)
    integer(c_int),value :: kind
    real(c_double),value :: d,t,dp_in,dp_out
    real(c_double),intent(out) :: shear
    integer(c_int),intent(out) :: status
    status=1;shear=0
    if (.not.all(ieee_is_finite([d,t,dp_in,dp_out]))) return
    if (d<=0.or.dp_in>=0.or.dp_out>=0) return
    if (kind==1) then
      shear=(t/d)*(1/dp_out-1/dp_in)
    else if (kind/=0) then
      return
    end if
    if (ieee_is_finite(shear)) status=0
  end subroutine
end module
