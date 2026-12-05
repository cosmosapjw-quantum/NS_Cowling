module gr_exterior_complex_contour
  use, intrinsic :: iso_c_binding, only: c_int,c_double,c_double_complex
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: gr_exterior_rhs
contains
  subroutine gr_exterior_rhs(ell,parity,xr,xi,kr,ki,dr,di,yr,yi,fr,fi,status) bind(c)
    integer(c_int),value :: ell,parity
    real(c_double),value :: xr,xi,kr,ki,dr,di
    real(c_double),intent(in) :: yr(2),yi(2)
    real(c_double),intent(out) :: fr(2),fi(2)
    integer(c_int),intent(out) :: status
    complex(c_double_complex) :: x,k,d,q,f,u,v,y(2),z(2)
    real(c_double) :: n,j
    status=1;fr=0;fi=0
    if (ell<2.or.ell>20.or.parity<0.or.parity>1) return
    if (.not.all(ieee_is_finite([xr,xi,kr,ki,dr,di,yr,yi]))) return
    x=cmplx(xr,xi,kind=c_double);k=cmplx(kr,ki,kind=c_double)
    d=cmplx(dr,di,kind=c_double);y=cmplx(yr,yi,kind=c_double)
    if (abs(x)<=tiny(1d0).or.abs(x-2)<=tiny(1d0).or.abs(k)<=tiny(1d0)) return
    q=1/x;f=1-2*q;j=real(ell*(ell+1),c_double)
    n=real((ell-1)*(ell+2),c_double)/2
    if (parity==0) then
      u=j-6*q
    else
      if (abs(n+3*q)<=tiny(1d0)) return
      u=2*(n*n*(n+1)+3*n*n*q+9*n*q*q+9*q*q*q)/(n+3*q)**2
    end if
    v=f*q*q*u
    z(1)=d*y(2)/f
    z(2)=d*(v*y(1)-cmplx(0d0,2d0,kind=c_double)*k*y(2))/f
    fr=real(z,c_double);fi=aimag(z)
    if (all(ieee_is_finite(fr)).and.all(ieee_is_finite(fi))) status=0
  end subroutine
end module
