module gr_axial_master
  use, intrinsic :: iso_c_binding, only: c_int,c_double,c_double_complex
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: gr_axial_coeff,gr_axial_rhs
contains
  subroutine gr_axial_coeff(ell,x,u,e,p,phi,la,gL,out,status) bind(c)
    integer(c_int),value :: ell
    real(c_double),value :: x,u,e,p,phi,la,gL
    real(c_double),intent(out) :: out(4)
    integer(c_int),intent(out) :: status
    real(c_double),parameter :: pi=acos(-1d0)
    real(c_double) :: j,B,F
    status=1;out=0
    if (ell<2.or.ell>20.or.x<=0.or.u<0.or.2*u>=1.or.e<0.or.p<0) return
    if (.not.all(ieee_is_finite([x,u,e,p,phi,la,gL]))) return
    j=real(ell*(ell+1),c_double);B=exp(2*la);F=exp(phi-la)
    out=[F,exp(2*phi)*((j-6*u)/x**2+4*pi*(e-p)), &
       B*((2*j-6)*u/x**2+4*pi*(e-p)),gL]
    if (all(ieee_is_finite(out)).and.F>0) status=0
  end subroutine
  subroutine gr_axial_rhs(ell,regular,x,wr,wi,c,yr,yi,fr,fi,status) bind(c)
    integer(c_int),value :: ell,regular
    real(c_double),value :: x,wr,wi
    real(c_double),intent(in) :: c(4),yr(2),yi(2)
    real(c_double),intent(out) :: fr(2),fi(2)
    integer(c_int),intent(out) :: status
    complex(c_double_complex) :: w2,y(2),f(2)
    real(c_double) :: k
    status=1;fr=0;fi=0
    if (ell<2.or.ell>20.or.x<=0.or.c(1)<=0.or.abs(wr)+abs(wi)<=0) return
    if (regular/=0.and.regular/=1) return
    if (.not.all(ieee_is_finite([x,wr,wi,c,yr,yi]))) return
    w2=cmplx(wr,wi,kind=c_double)**2;y=cmplx(yr,yi,kind=c_double)
    k=real(ell+1,c_double)
    if (regular==1) then
      f(1)=y(2)
      f(2)=-(2*k/x+c(4))*y(2)+(c(3)-w2/c(1)**2-k*c(4)/x)*y(1)
    else
      f(1)=y(2)/c(1);f(2)=(c(2)-w2)*y(1)/c(1)
    end if
    fr=real(f,c_double);fi=aimag(f)
    if (all(ieee_is_finite(fr)).and.all(ieee_is_finite(fi))) status=0
  end subroutine
end module
