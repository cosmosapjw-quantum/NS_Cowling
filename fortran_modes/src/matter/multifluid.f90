module gr_multifluid_material
  use iso_c_binding, only: c_double, c_int
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
contains
  subroutine gr_multifluid_local(n,p,mn,mp,knn,knp,kpp,entr,out,status) bind(C)
    real(c_double), value :: n,p,mn,mp,knn,knp,kpp,entr
    real(c_double), intent(out) :: out(13)
    integer(c_int), intent(out) :: status
    real(c_double) :: mu,chi,press,mix,h11,h12,h22,s11,s12,s22
    real(c_double) :: l11,l21,l22sq,l22,q11,q12,q22,hi,lo
    status=1
    out=0
    if (.not.all(ieee_is_finite([n,p,mn,mp,knn,knp,kpp,entr]))) return
    if (min(n,p,mn,mp)<=0) return
    mu=mn+knn*n+knp*p
    chi=mp+knp*n+kpp*p
    status=2
    if (min(mu,chi)<=0) return
    mix=entr*n*p
    h11=n*mu-mix
    h12=mix
    h22=p*chi-mix
    status=3
    if (h11<=0) return
    l11=sqrt(h11)
    l21=h12/l11
    l22sq=h22-l21*l21
    if (l22sq<=0) return
    l22=sqrt(l22sq)
    s11=n*n*knn
    s12=n*p*knp
    s22=p*p*kpp
    status=4
    if (s11<=0) return
    if (s22-(s12/sqrt(s11))**2<=0) return
    ! L^{-1} S L^{-T}, where H=L L^T. Compute the smaller eigenvalue
    ! using det(S)/det(H) divided by the larger eigenvalue.
    q11=s11/h11
    q12=(s12/l11-q11*l21)/l22
    q22=(s22-q11*l21*l21-2*q12*l21*l22)/l22sq
    hi=(q11+q22+hypot(q11-q22,2*q12))/2
    status=5
    if (hi<=0 .or. hi>1) return
    lo=((s11/h11)*((s22-(s12/sqrt(s11))**2)/l22sq))/hi
    if (lo<=0) return
    press=(s11+2*s12+s22)/2
    out=[n*mn+p*mp+press,press,mu,chi,h11,h12,h22,s11,s12,s22,lo,hi,2*press/(n*mu+p*chi)]
    if (.not.all(ieee_is_finite(out))) return
    status=0
  end subroutine
end module
