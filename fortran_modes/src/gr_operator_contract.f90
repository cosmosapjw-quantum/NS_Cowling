! G04 real point linearization; separate real/imag calls by Python.
! Index order: dg(k,a,b)=partial_k g_ab; ddg(k,l,a,b).
! R_ab=partial_c Gamma^c_ab - partial_b Gamma^c_ac + quadratic terms.
module gr_operator_contract
 use iso_c_binding, only: c_double,c_int
 use,intrinsic :: ieee_arithmetic, only: ieee_is_finite
 implicit none
contains
 subroutine gr_linearize_point(g,iv,dg,ddg,h,dh,ddh,ein,dein,ga,ca,status) bind(C,name="gr_linearize_point")
  real(c_double), intent(in) :: g(4,4),iv(4,4),dg(4,4,4),ddg(4,4,4,4),h(4,4),dh(4,4,4),ddh(4,4,4,4)
  real(c_double), intent(out) :: ein(4,4),dein(4,4),ga(4,4,4),ca(4,4,4)
  integer(c_int), intent(out) :: status
  real(c_double) :: di(4,4),ip(4,4,4),dip(4,4,4),cp(4,4,4,4),gp(4,4,4,4)
  real(c_double) :: ric(4,4),dric(4,4),rs,drs,c,dc,pc,pdc
  integer :: a,b,j,d,k,l
  status=1;ein=0d0;dein=0d0;ga=0d0;ca=0d0
  if (.not.all(ieee_is_finite(g)).or..not.all(ieee_is_finite(iv))) return
  if (.not.all(ieee_is_finite(dg)).or..not.all(ieee_is_finite(ddg))) return
  if (.not.all(ieee_is_finite(h)).or..not.all(ieee_is_finite(dh)).or..not.all(ieee_is_finite(ddh))) return
  di=-matmul(matmul(iv,h),iv)
  do k=1,4
   ip(k,:,:)=-matmul(matmul(iv,dg(k,:,:)),iv)
   dip(k,:,:)=-matmul(matmul(ip(k,:,:),h),iv)-matmul(matmul(iv,dh(k,:,:)),iv)-matmul(matmul(iv,h),ip(k,:,:))
  end do
  gp=0d0;cp=0d0
  do j=1,4
   do b=1,4
    do a=1,4
     do d=1,4
      c=dg(b,d,j)+dg(j,d,b)-dg(d,b,j)
      dc=dh(b,d,j)+dh(j,d,b)-dh(d,b,j)
      ga(a,b,j)=ga(a,b,j)+0.5d0*iv(a,d)*c
      ca(a,b,j)=ca(a,b,j)+0.5d0*(di(a,d)*c+iv(a,d)*dc)
      do k=1,4
       pc=ddg(k,b,d,j)+ddg(k,j,d,b)-ddg(k,d,b,j)
       pdc=ddh(k,b,d,j)+ddh(k,j,d,b)-ddh(k,d,b,j)
       gp(k,a,b,j)=gp(k,a,b,j)+0.5d0*(ip(k,a,d)*c+iv(a,d)*pc)
       cp(k,a,b,j)=cp(k,a,b,j)+0.5d0*(dip(k,a,d)*c+ip(k,a,d)*dc+di(a,d)*pc+iv(a,d)*pdc)
      end do
     end do
    end do
   end do
  end do
  ric=0d0;dric=0d0
  do j=1,4
   do b=1,4
    do a=1,4
     ric(b,j)=ric(b,j)+gp(a,a,b,j)-gp(j,a,b,a)
     dric(b,j)=dric(b,j)+cp(a,a,b,j)-cp(j,a,b,a)
     do l=1,4
      ric(b,j)=ric(b,j)+ga(a,a,l)*ga(l,b,j)-ga(a,j,l)*ga(l,b,a)
      dric(b,j)=dric(b,j)+ca(a,a,l)*ga(l,b,j)+ga(a,a,l)*ca(l,b,j) &
                 -ca(a,j,l)*ga(l,b,a)-ga(a,j,l)*ca(l,b,a)
     end do
    end do
   end do
  end do
  rs=sum(iv*ric);drs=sum(di*ric)+sum(iv*dric)
  ein=ric-0.5d0*g*rs
  dein=dric-0.5d0*(h*rs+g*drs)
  if (.not.all(ieee_is_finite(ein)).or..not.all(ieee_is_finite(dein))) return
  if (.not.all(ieee_is_finite(ga)).or..not.all(ieee_is_finite(ca))) return
  status=0
 end subroutine
end module
