module gr_matching_determinant
  use, intrinsic :: iso_c_binding, only: c_int,c_double,c_double_complex
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: gr_match_det
contains
  subroutine gr_match_det(n,ar,ai,dr,di,status) bind(c)
    integer(c_int), value :: n
    real(c_double), intent(in) :: ar(n,n),ai(n,n)
    real(c_double), intent(out) :: dr,di
    integer(c_int), intent(out) :: status
    complex(c_double_complex) :: a(5,5),detv,tmp,row(5)
    integer :: i,j,k,p
    status=1;dr=0;di=0
    if (n/=2.and.n/=5) return
    if (.not.all(ieee_is_finite(ar)).or..not.all(ieee_is_finite(ai))) return
    a=0; a(1:n,1:n)=cmplx(ar,ai,kind=c_double)
    detv=1
    do k=1,n
      p=k-1+maxloc(abs(a(k:n,k)),dim=1)
      if (abs(a(p,k))<=tiny(1d0)) then
        status=0
        return
      end if
      if (p/=k) then
        row=a(k,:);a(k,:)=a(p,:);a(p,:)=row;detv=-detv
      end if
      detv=detv*a(k,k)
      do i=k+1,n
        tmp=a(i,k)/a(k,k)
        do j=k+1,n
          a(i,j)=a(i,j)-tmp*a(k,j)
        end do
      end do
    end do
    dr=real(detv,c_double);di=aimag(detv)
    if (ieee_is_finite(dr).and.ieee_is_finite(di)) status=0
  end subroutine
end module
