! Plane-interface principal-symbol control in a comoving orthonormal frame.
! H and S have energy-density units, speeds are measured in c. Symmetric
! matrices are packed (11,12,22); the locked side has scalar impedance zr.
module superfluid_blocks
  use iso_c_binding, only: dp => c_double, c_int
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
contains
  subroutine gr_superfluid_contact(h,s,zr,incident,z,reflected,transmitted,status) bind(C)
    real(dp), intent(in) :: h(3),s(3),incident(2)
    real(dp), value :: zr
    real(dp), intent(out) :: z(3),reflected(2),transmitted
    integer(c_int), intent(out) :: status
    real(dp) :: dh,ds,d,t,ze(2)
    z=0; reflected=0; transmitted=0; status=1
    if (.not.all(ieee_is_finite([h,s,zr,incident]))) return
    if (zr<=0 .or. h(1)<=0 .or. s(1)<=0) return
    dh=h(1)*h(3)-h(2)**2
    ds=s(1)*s(3)-s(2)**2
    if (min(dh,ds)<=0) return
    d=sqrt(ds)/sqrt(dh)
    t=(h(3)*s(1)+h(1)*s(3)-2*h(2)*s(2))/dh
    z=(s+d*h)/sqrt(t+2*d)
    ze=[z(1)+z(2),z(2)+z(3)]
    transmitted=2*dot_product(ze,incident)/(zr+sum(ze))
    reflected=transmitted-incident
    if (all(ieee_is_finite([z,reflected,transmitted]))) status=0
  end subroutine
end module
