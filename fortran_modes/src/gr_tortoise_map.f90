module gr_tortoise_map
  use, intrinsic :: iso_c_binding, only: c_double,c_int
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: gr_tortoise_rate
contains
  subroutine gr_tortoise_rate(phi,la,out,status) bind(c)
    real(c_double),value :: phi,la
    real(c_double),intent(out) :: out(1)
    integer(c_int),intent(out) :: status
    status=1;out=0
    if (.not.all(ieee_is_finite([phi,la]))) return
    out(1)=exp(la-phi)
    if (ieee_is_finite(out(1)).and.out(1)>0) status=0
  end subroutine
end module
