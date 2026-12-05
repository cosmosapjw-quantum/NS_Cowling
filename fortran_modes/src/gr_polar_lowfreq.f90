module gr_polar_lowfreq
  use, intrinsic :: iso_c_binding, only: c_double,c_double_complex,c_int
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: gr_polar_lowfreq_rhs
contains
  subroutine gr_polar_lowfreq_rhs(ell,wr,wi,hc,ce,q,yr,yi,fr,fi,status) bind(c)
    integer(c_int),value :: ell
    real(c_double),value :: wr,wi,hc,ce
    real(c_double),intent(in) :: q(10),yr(4),yi(4)
    real(c_double),intent(out) :: fr(6),fi(6)
    integer(c_int),intent(out) :: status
    real(c_double),parameter :: pi=acos(-1d0),kap=8*pi
    real(c_double) :: x,u,e,p,phi,la,gx,chi,h,aa,bb,bl,nn,jj,g,d,qm,b
    complex(c_double_complex) :: w2,y(4),z(6),h1,k,ww,v,h0,uu,buoy
    status=1;fr=0;fi=0
    if (ell<2.or.ell>20.or.hc<=0.or.ce<=0.or.ce>1) return
    if (.not.all(ieee_is_finite([wr,wi,hc,ce,q,yr,yi]))) return
    x=q(1);u=q(2);e=q(3);p=q(4);phi=q(5);la=q(6);gx=q(7);chi=q(10)
    h=e+p
    if (x<=0.or.x>=1.or.u<0.or.2*u>=1.or.p<0.or.h<=0.or.chi<=0.or.chi>1) return
    aa=exp(2*phi);bb=exp(2*la);bl=exp(la);g=x*gx
    nn=real((ell-1)*(ell+2),c_double)/2;jj=real(ell*(ell+1),c_double)
    w2=cmplx(wr,wi,kind=c_double)**2;y=cmplx(yr,yi,kind=c_double)
    h1=y(1);k=y(2);ww=y(3);v=y(4)
    d=nn+3*u-4*pi*x*x*e;qm=u+4*pi*x*x*p
    if (d<=0) return
    h0=(-(jj*qm/2-w2*x*x/(aa*bb))*h1+ &
         (nn-w2*x*x/aa-bb*qm*(3*u-1+4*pi*x*x*p))*k+ &
         kap*x*x*h*(gx/bl*ww+w2/aa*v))/d
    uu=w2/aa*v+gx/bl*ww+h0/2
    b=g*(chi-ce)/(chi*ce)
    buoy=0
    if (abs(w2)<=tiny(1d0)) then
      if (abs(chi-ce)>0.or.abs(wr)+abs(wi)>0) return
    else
      buoy=x*aa*b/(2*w2)*(h0+2*gx/bl*ww)
    end if
    z(1)=-(ell+1+2*u*bb+4*pi*x*x*bb*(p-e))*h1+bb*(h0+k-2*kap*h*v)
    z(2)=h0+jj*h1/2-(ell+1-x*g)*k-kap*h*bl*ww
    z(3)=-(ell+1)*ww+bl*(x*x*(uu/chi+h0/2+k)-jj*v)
    z(4)=(x*b+2*x*g-ell)*v+buoy+x*x*h1-bl*ww
    z(5)=h0;z(6)=h*exp(phi)*uu/hc
    fr=real(z,c_double);fi=aimag(z)
    if (all(ieee_is_finite(fr)).and.all(ieee_is_finite(fi))) status=0
  end subroutine
end module
