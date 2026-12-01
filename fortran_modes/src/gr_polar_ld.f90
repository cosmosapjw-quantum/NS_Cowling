module gr_polar_ld
  use, intrinsic :: iso_c_binding, only: c_double,c_double_complex,c_int
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: gr_polar_ld_rhs
contains
  subroutine gr_polar_ld_rhs(ell,wr,wi,hc,q,yr,yi,fr,fi,status) bind(c)
    integer(c_int),value :: ell
    real(c_double),value :: wr,wi,hc
    real(c_double),intent(in) :: q(10),yr(4),yi(4)
    real(c_double),intent(out) :: fr(6),fi(6)
    integer(c_int),intent(out) :: status
    real(c_double),parameter :: pi=acos(-1d0),kap=8*pi
    real(c_double) :: x,u,e,p,phi,la,gx,gp,l,chi,h,aa,bb,bl,nn,ll,g,d,qm,grav
    complex(c_double_complex) :: w2,y(4),z(6),h1,k,ww,xx,h0,v,legacy
    status=1; fr=0; fi=0
    if (ell<2 .or. ell>20 .or. hc<=0) return
    if (.not.all(ieee_is_finite([wr,wi,hc,q,yr,yi]))) return
    if (abs(wr)+abs(wi)<=0) return
    x=q(1);u=q(2);e=q(3);p=q(4);phi=q(5);la=q(6)
    gx=q(7);gp=q(8);l=q(9);chi=q(10)
    h=e+p
    if (x<=0 .or. x>=1 .or. u<0 .or. 2*u>=1 .or. p<0 .or. h<=0) return
    if (chi<=0 .or. chi>1) return
    aa=exp(2*phi);bb=exp(2*la);bl=exp(la);g=x*gx
    nn=real((ell-1)*(ell+2),c_double)/2;ll=real(ell*(ell+1),c_double)
    w2=cmplx(wr,wi,kind=c_double)**2
    y=cmplx(yr,yi,kind=c_double)
    h1=y(1);k=y(2);ww=y(3);xx=hc*y(4)
    d=3*u+nn+4*pi*x*x*p
    qm=u+4*pi*x*x*p
    legacy=ll*qm/2-w2*x*x/(aa*bb)
    h0=(kap*x*x*exp(-phi)*xx-legacy*h1+ &
        (nn-w2*x*x/aa-bb*qm*(3*u-1+4*pi*x*x*p))*k)/d
    v=(exp(phi)*xx/h-gx*exp(2*phi-la)*ww-aa*h0/2)/w2
    z(1)=-(ell+1+2*u*bb+4*pi*x*x*bb*(p-e))*h1+bb*(h0+k-2*kap*h*v)
    z(2)=h0+ll*h1/2-(ell+1-x*g)*k-kap*h*bl*ww
    z(3)=-(ell+1)*ww+bl*(x*x*(exp(-phi)*xx/(h*chi)+h0/2+k)-ll*v)
    grav=exp(-la)*(gp-l*g-2*gx)
    z(4)=(-ell*xx+h*exp(phi)*((1-x*g)*h0/2+(x*x*w2/aa+ll/2)*h1/2+ &
         (3*x*g-1)*k/2-ll*gx*v-(4*pi*h*bl+w2*bl/aa-grav)*ww))/hc
    z(5)=h0;z(6)=v
    fr=real(z,c_double);fi=aimag(z)
    if (all(ieee_is_finite(fr)) .and. all(ieee_is_finite(fi))) status=0
  end subroutine
end module
