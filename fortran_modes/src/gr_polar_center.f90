module gr_polar_center
  use, intrinsic :: iso_c_binding, only: c_double,c_double_complex,c_int
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: gr_polar_center_basis
contains
  subroutine gr_polar_center_basis(ell,wr,wi,hc,phi,g1,br,bi,status) bind(c)
    integer(c_int),value :: ell
    real(c_double),value :: wr,wi,hc,phi,g1
    real(c_double),intent(out) :: br(4,2),bi(4,2)
    integer(c_int),intent(out) :: status
    complex(c_double_complex) :: b(4,2),w2
    status=1;br=0;bi=0
    if (ell<2 .or. ell>20 .or. hc<=0 .or. abs(wr)+abs(wi)<=0) return
    if (.not.all(ieee_is_finite([wr,wi,hc,phi,g1]))) return
    w2=cmplx(wr,wi,kind=c_double)**2
    b=0
    b(:,1)=[cmplx(2d0/(ell+1),0d0,kind=c_double),cmplx(1d0,0d0,kind=c_double), &
        cmplx(0d0,0d0,kind=c_double),cmplx(exp(phi)/2,0d0,kind=c_double)]
    b(1,2)=16d0*acos(-1d0)*hc/(ell*(ell+1))
    b(3,2)=1
    b(4,2)=exp(phi)*(g1-w2*exp(-2*phi)/ell)
    br=real(b,c_double);bi=aimag(b)
    if (all(ieee_is_finite(br)) .and. all(ieee_is_finite(bi))) status=0
  end subroutine
end module
