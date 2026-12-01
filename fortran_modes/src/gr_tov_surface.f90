! Surface policy must be explicit: a positive pressure cannot be vacuum.
module gr_tov_surface
 use iso_c_binding, only: c_double,c_int
 use,intrinsic :: ieee_arithmetic, only: ieee_is_finite
 implicit none
contains
 subroutine gr_surface_match(r,m,p,policy,phi,lambda,g,matched,status) bind(C,name="gr_surface_match")
  real(c_double),value :: r,m,p
  integer(c_int),value :: policy
  real(c_double),intent(out) :: phi,lambda,g
  integer(c_int),intent(out) :: matched,status
  real(c_double) :: f
  real(c_double),parameter :: pi=acos(-1d0)
  matched=0;status=1;phi=0d0;lambda=0d0;g=0d0
  if (.not.all(ieee_is_finite([r,m,p]))) return
  if (r<=0d0.or.m<=0d0.or.p<0d0) return
  f=1d0-2d0*m/r
  if (f<=64d0*epsilon(f)) return
  if (policy==1) then
    if (p>0d0) return
    matched=1
  else if (policy==0) then
    if (p<=0d0) return
  else
    return
  end if
  phi=0.5d0*log(f);lambda=-phi
  g=(m+4d0*pi*r**3*p)/(r*r*f)
  if (.not.all(ieee_is_finite([phi,lambda,g]))) then
   matched=0
   return
  end if
  status=0
 end subroutine
end module
