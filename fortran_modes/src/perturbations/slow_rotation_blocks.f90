! G21 point residuals for LAF leading isentropic inertial modes.
! q=(H,Hprime,Phi_x,Phi+Lambda derivative,exp(2Lambda),exp(-2Phi),w,wprime,Hc).
! v(component,derivative,offset): component U,h,W,V; derivative 0,1,2;
! offset l-2,...,l+2. x=r/R. kappa=-omega_co/Omega.
module gr_laf_rotation_blocks
 use iso_c_binding, only:c_int,c_double
 use,intrinsic::ieee_arithmetic, only:ieee_is_finite
 implicit none
contains
 pure real(c_double) function Q(l,m)
 integer,intent(in)::l,m
 Q=0d0
 if(l>abs(m)) Q=sqrt(real(l*l-m*m,c_double)/real(4*l*l-1,c_double))
 end function
 subroutine gr_laf_point(l,m,x,k,qb,v,res,status) bind(C,name="gr_laf_point")
 integer(c_int),value::l,m
 real(c_double),value::x,k
 real(c_double),intent(in)::qb(9),v(4,0:2,-2:2)
 real(c_double),intent(out)::res(4)
 integer(c_int),intent(out)::status
 real(c_double)::H,Hp,g,S,B,N,w,wp,Hc,T,L0,q0,q1,qm,q2,pi
 real(c_double)::dn(4,-2:2),dw(4,-2:2)
 status=1;res=0d0
 if(x<=0d0.or.l<2.or.abs(m)<2.or.l<abs(m))return
 if(.not.all(ieee_is_finite(qb)).or..not.all(ieee_is_finite(v)).or..not.ieee_is_finite(k))return
 H=qb(1);Hp=qb(2);g=qb(3);S=qb(4);B=qb(5);N=qb(6);w=qb(7);wp=qb(8);Hc=qb(9)
 if(Hc<=0d0)return
 pi=acos(-1d0);T=wp+2*w/x-2*g*w;L0=l*(l+1d0)
 q0=Q(l,m);q1=Q(l+1,m);qm=Q(l-1,m);q2=Q(l+2,m)
 dn=N*(v(:,1,:)-2*g*v(:,0,:));dw=N*(w*v(:,1,:)+(wp-2*g*w)*v(:,0,:))
 res(1)=(H*(v(3,0,0)+x*v(3,1,0)-L0*v(4,0,0))+x*(Hp+H*S)*v(3,0,0))/Hc
 res(2)=v(2,2,0)-S*v(2,1,0)+((2-L0)*B/x**2-2*S/x-2/x**2)*v(2,0,0)-4*S*v(1,0,0)/x
 res(3)=L0*k*(v(1,0,0)+v(2,0,0))-2*m*w*v(1,0,0) &
   +(l+1)*q0*(x*T*v(3,0,-1)-2*(l-1)*w*v(4,0,-1)) &
   -l*q1*(x*T*v(3,0,1)+2*(l+2)*w*v(4,0,1))
 res(4)=(l-2)*qm*q0*(-2*dw(1,-2)+(l-1)*N*T*v(1,0,-2)) &
   +q0*(-2*m*dw(4,-1)+m*(l-1)*N*T*v(4,0,-1)) &
   +m*k*(dn(1,0)+dn(2,0))+2*((l+1)*q0*q0-l*q1*q1)*dw(1,0) &
   +N*T*(m*m+L0*(q1*q1+q0*q0-1))*v(1,0,0) &
   -q1*(2*m*dw(4,1)+m*(l+2)*N*T*v(4,0,1)) &
   +(l+3)*q1*q2*(2*dw(1,2)+(l+2)*N*T*v(1,0,2))
 if(l>abs(m))res(4)=res(4)+q0*(l-1)*k*(dn(4,-1)+N*B*(16*pi*x*H/((l-1)*l)-1/x)*v(3,0,-1))
 res(4)=res(4)-q1*(l+2)*k*(dn(4,1)+N*B*(16*pi*x*H/((l+1)*(l+2))-1/x)*v(3,0,1))
 if(.not.all(ieee_is_finite(res)))return
 status=0
 end subroutine
end module
