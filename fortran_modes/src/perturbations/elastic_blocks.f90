module gr_elastic_blocks
 use iso_c_binding,only:c_int,c_double,c_double_complex
 use,intrinsic::ieee_arithmetic,only:ieee_is_finite
 implicit none
contains
 subroutine gr_elastic_axial_rhs(l,x,wr,wi,f,a,h,mu,yr,yi,rr,ri,status) bind(C,name="gr_elastic_axial_rhs")
 integer(c_int),value::l
 real(c_double),value::x,wr,wi,f,a,h,mu
 real(c_double),intent(in)::yr(4),yi(4)
 real(c_double),intent(out)::rr(4),ri(4)
 integer(c_int),intent(out)::status
 complex(c_double_complex)::w,y(4),z(4)
 real(c_double)::lm,pi
 status=1;rr=0d0;ri=0d0
 if(l<2.or.x<=0d0.or.f<=0d0.or.a<=0d0.or.h<=0d0.or.mu<=0d0)return
 if(.not.all(ieee_is_finite(yr)).or..not.all(ieee_is_finite(yi)))return
 w=cmplx(wr,wi,kind=c_double);y=cmplx(yr,yi,kind=c_double)
 lm=real((l-1)*(l+2),c_double);pi=acos(-1d0)
 z(1)=-x*x*(y(2)+16*pi*a*mu*y(3))/f
 z(2)=(w*w*y(1)/x**2-a*(lm*y(1)+16*pi*y(4))/x**4)/f
 z(3)=(y(4)/(mu*x**4)-y(1)/x**2)/f
 z(4)=(-x**4*h*(y(2)+w*w*y(3))+lm*a*mu*x*x*y(3))/f
 rr=real(z,c_double);ri=aimag(z)
 if(.not.all(ieee_is_finite(rr)).or..not.all(ieee_is_finite(ri)))return
 status=0
 end subroutine
end module
