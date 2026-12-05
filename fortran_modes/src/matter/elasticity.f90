module gr_elastic_material
 use iso_c_binding, only:c_int,c_double
 use,intrinsic::ieee_arithmetic, only:ieee_is_finite
 implicit none
contains
 subroutine gr_elastic_stress(mu,g,p,status) bind(C,name="gr_elastic_stress")
 real(c_double),value::mu
 real(c_double),intent(in)::g(3,3)
 real(c_double),intent(out)::p(3,3)
 integer(c_int),intent(out)::status
 real(c_double)::tr
 integer::i
 status=1;p=0d0
 if(.not.ieee_is_finite(mu).or.mu<0d0.or..not.all(ieee_is_finite(g)))return
 if(maxval(abs(g-transpose(g)))>1d-13)return
 tr=(g(1,1)+g(2,2)+g(3,3))/3d0
 p=-mu*g
 do i=1,3
  p(i,i)=p(i,i)+mu*tr
 end do
 status=0
 end subroutine
end module
