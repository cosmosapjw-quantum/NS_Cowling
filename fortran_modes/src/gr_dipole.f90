module gr_dipole
  use, intrinsic :: iso_c_binding, only: c_double,c_int
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: gr_dipole_rhs
contains
  subroutine gr_dipole_rhs(r,rs,aa,bb,g,l,h,chi,pp,ep,w,a,c,u0,out,status) bind(c)
    real(c_double),value :: r,rs,aa,bb,g,l,h,chi,pp,ep,w,a,c,u0
    real(c_double),intent(out) :: out(9)
    integer(c_int),intent(out) :: status
    real(c_double),parameter :: k=8d0*acos(-1d0)
    real(c_double) :: u,b,ap,dp,v,d,de,cp,up,bp
    status=1; out=0
    if (.not.all(ieee_is_finite([r,rs,aa,bb,g,l,h,chi,pp,ep,w,a,c,u0]))) return
    if (r<=0 .or. rs<=0 .or. r>=rs .or. aa<=0 .or. bb<=0 .or. h<=0) return
    if (chi<=0 .or. chi>1 .or. w<=0) return
    u=rs*u0
    b=-r*c-k*bb*h*r*r*u
    ap=(1/r-g)*a+(1/r+g)*c+w*w*b/aa
    dp=((1-bb-g*r)*a-g*r*c-r*w*w*b/aa)/(k*bb*r*r)
    v=aa*(dp/h+a/2)/(w*w*r)
    d=dp+pp*u
    de=d/chi-ep*u
    cp=k*bb*r*de+(2*l-(bb+1)/r)*c
    up=(-d/(h*chi)-(2/r+l)*u+2*v/r-c/2)/rs
    bp=bb*c+(l-g)*b-2*k*bb*h*r*v
    out=[ap,cp,up,b,dp,de,v,d,bp]
    if (all(ieee_is_finite(out))) status=0
  end subroutine
end module
