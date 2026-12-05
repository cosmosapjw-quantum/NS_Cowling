! G03 native geometric-km point kernel; no implicit EOS or time normalization.
module gr_background_contract
 use iso_c_binding, only: c_double,c_int
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
 implicit none
contains
 subroutine gr_tov_rhs(x,y,p,e,dx,dy,status) bind(C,name="gr_tov_rhs")
  real(c_double), value :: x,y,p,e
  real(c_double), intent(out) :: dx,dy
  integer(c_int), intent(out) :: status
  real(c_double) :: q,f
  real(c_double),parameter :: pi=acos(-1d0)
  status=1;dx=0d0;dy=0d0
  if (.not.all(ieee_is_finite([x,y,p,e]))) return
  if (x<=0d0.or.y<=0d0.or.y>=0.5d0.or.p<0d0.or.e<0d0) return
  q=y+4d0*pi*x*p
  if (q<=0d0.or..not.ieee_is_finite(q)) return
  f=(1d0-2d0*y)/q
  dx=-2d0*x*f;dy=-(4d0*pi*x*e-y)*f
  if (.not.all(ieee_is_finite([dx,dy]))) return
  status=0
 end subroutine
end module
