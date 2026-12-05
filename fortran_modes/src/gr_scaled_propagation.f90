module gr_scaled_propagation
  use, intrinsic :: iso_c_binding, only: c_int,c_double
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: gr_scale_columns
contains
  subroutine gr_scale_columns(m,n,ar,ai,br,bi,sc,status) bind(c)
    integer(c_int),value :: m,n
    real(c_double),intent(in) :: ar(m,n),ai(m,n)
    real(c_double),intent(out) :: br(m,n),bi(m,n),sc(n)
    integer(c_int),intent(out) :: status
    real(c_double) :: a
    integer :: j
    status=1; br=0;bi=0;sc=0
    if(m<=0.or.n<=0.or.m>2052.or.n>2052) return
    if(.not.all(ieee_is_finite(ar)).or..not.all(ieee_is_finite(ai))) return
    do j=1,n
      a=max(maxval(abs(ar(:,j))),maxval(abs(ai(:,j))))
      if(a<=tiny(1d0)) return
      sc(j)=a*sqrt(sum((ar(:,j)/a)**2+(ai(:,j)/a)**2))
      if(.not.ieee_is_finite(sc(j))) return
      br(:,j)=ar(:,j)/sc(j);bi(:,j)=ai(:,j)/sc(j)
    end do
    status=0
  end subroutine
end module
