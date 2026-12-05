! G20 Hartle point kernel, x=r/R, normalized Omega*R/c=1.
module gr_slow_rotation
 use iso_c_binding, only: c_double,c_int
 use,intrinsic :: ieee_arithmetic, only: ieee_is_finite
 implicit none
contains
 subroutine gr_slow_rotation_rhs(x,q,y,out,status) bind(C,name="gr_slow_rotation_rhs")
  real(c_double),value :: x
  real(c_double),intent(in) :: q(6),y(8)
  real(c_double),intent(out) :: out(8)
  integer(c_int),intent(out) :: status
  real(c_double) :: u,e,p,phi,g,de,w,d,m0,p0,hp,vp,hh,vh,f,H,j2,l,dj2,s,B,a,c,src
  real(c_double),parameter :: pi=acos(-1d0)
  status=1;out=0d0
  if (.not.ieee_is_finite(x).or..not.all(ieee_is_finite(q)).or..not.all(ieee_is_finite(y))) return
  u=q(1);e=q(2);p=q(3);phi=q(4);g=q(5);de=q(6)
  if (x<=0d0.or.g<=0d0.or.e<0d0.or.p<0d0.or.de<0d0) return
  f=1d0-2d0*u/x
  if (f<=0d0) return
  w=y(1);d=y(2);m0=y(3);p0=y(4);hp=y(5);vp=y(6);hh=y(7);vh=y(8)
  H=e+p;j2=exp(-2d0*phi)*f;l=-4d0*pi*x*H/f;dj2=2d0*l*j2
  s=x**4*j2*d*d/6d0-x**3*dj2*w*w/3d0
  B=1d0/(2d0*(x-2d0*u)*g)
  a=-2d0*g+x*B*(8d0*pi*H-4d0*u/x**3);c=-4d0*B/x
  src=(x*g-B)*x**3*j2*d*d/6d0-(x*g+B)*x*x*dj2*w*w/3d0
  out(1)=d;out(2)=-(4d0/x+l)*d-4d0*l*w/x
  out(3)=4d0*pi*x*x*de*p0+x**4*j2*d*d/12d0-x**3*dj2*w*w/3d0
  out(4)=-m0*(1d0+8d0*pi*x*x*p)/(x-2d0*u)**2-4d0*pi*H*x*x*p0/(x-2d0*u) &
   +x**4*j2*d*d/(12d0*(x-2d0*u))+exp(-2d0*phi)*(2d0*x*w*w+2d0*x*x*w*d-2d0*g*x*x*w*w)/3d0
  out(5)=a*hp+c*vp+src;out(6)=-2d0*g*hp+(1d0/x+g)*s
  out(7)=a*hh+c*vh;out(8)=-2d0*g*hh
  if (.not.all(ieee_is_finite(out))) return
  status=0
 end subroutine
end module
