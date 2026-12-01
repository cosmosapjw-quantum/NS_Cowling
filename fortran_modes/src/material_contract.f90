! G02 phase-local conservative material endpoint.
! Explicit available bulk data only; no EOS interpolation or phase conversion.
module material_contract
  use iso_c_binding, only: c_double, c_int
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: material_response_point
contains
  subroutine material_response_point(e,p,chi_eq,b_frozen,has_frozen,closure,scope, &
      chi,bulk,gamma,gamma_valid,status) bind(C,name="material_response_point")
    real(c_double),value :: e,p,chi_eq,b_frozen
    integer(c_int),value :: has_frozen,closure,scope
    real(c_double),intent(out) :: chi,bulk,gamma
    integer(c_int),intent(out) :: gamma_valid,status
    real(c_double) :: h,q,b,g
    ! 0 accepted; 1 invalid; 2 underspecified; 3 noncausal/unstable;
    ! 4 geometry-only/vacuum. Numeric zero outputs on failure are NOT values.
    chi=0d0;bulk=0d0;gamma=0d0;gamma_valid=0;status=1
    if (scope/=0 .and. scope/=1 .and. scope/=2) return
    if (closure/=1 .and. closure/=2 .and. closure/=3) return
    if (has_frozen/=0 .and. has_frozen/=1) return
    if (scope/=0) then
      status=4
      return
    end if
    if (.not. ieee_is_finite(e) .or. .not. ieee_is_finite(p) .or. &
        .not. ieee_is_finite(chi_eq) .or. .not. ieee_is_finite(b_frozen)) return
    if (e<=0d0 .or. p<0d0) return
    if (e>huge(e)-p) return
    h=e+p
    if (chi_eq<=0d0 .or. chi_eq>1d0) then
      status=3
      return
    end if
    if (closure==3 .or. (closure==2 .and. has_frozen==0)) then
      status=2
      return
    end if
    if (closure==1) then
      q=chi_eq
    else
      if (b_frozen<=0d0 .or. b_frozen>h) then
        status=3
        return
      end if
      q=b_frozen/h
    end if
    if (q<tiny(q) .or. q>1d0) then
      status=3
      return
    end if
    b=h*q
    if (.not. ieee_is_finite(b) .or. b<tiny(b)) return
    g=0d0
    if (p>0d0) then
      if (p<1d0) then
        if (b>huge(b)*p) return
      end if
      g=b/p
      if (.not. ieee_is_finite(g) .or. g<tiny(g)) return
      gamma_valid=1
    end if
    chi=q;bulk=b;gamma=g;status=0
  end subroutine material_response_point
end module material_contract
