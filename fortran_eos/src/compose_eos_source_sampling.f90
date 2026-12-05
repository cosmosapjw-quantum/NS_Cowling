! N02 phase-local source sampling grid. Mirrors C20 uniform-s samples,
! one-sided knot neighbors and logarithmic surface refinement.
module compose_eos_source_sampling
  use iso_c_binding,only:c_double,c_int
  use,intrinsic::ieee_arithmetic,only:ieee_is_finite
  implicit none
  private
  public::source_phase_grid
  interface
    function cpow(x,y) bind(c,name="pow") result(z)
      import c_double
      real(c_double),value::x,y
      real(c_double)::z
    end function
  end interface
contains
  recursive subroutine sort(a,lo,hi)
    real(c_double),intent(inout)::a(:)
    integer,intent(in)::lo,hi
    integer::i,j
    real(c_double)::pivot,t
    if(lo>=hi)return
    i=lo;j=hi;pivot=a(lo+(hi-lo)/2)
    do
      do while(a(i)<pivot)
        i=i+1
      enddo
      do while(a(j)>pivot)
        j=j-1
      enddo
      if(i>j)exit
      t=a(i);a(i)=a(j);a(j)=t;i=i+1;j=j-1
      if(i>j)exit
    enddo
    if(lo<j)call sort(a,lo,j)
    if(i<hi)call sort(a,i,hi)
  end subroutine
  subroutine source_phase_grid(hstart,hsurface,hbegin,hend,nb,breaks,samples,extras, &
       cap,grid,hvals,count,status) bind(c)
    real(c_double),value::hstart,hsurface,hbegin,hend
    integer(c_int),value::nb,samples,extras,cap
    real(c_double),intent(in)::breaks(nb)
    real(c_double),intent(out)::grid(cap),hvals(cap)
    integer(c_int),intent(out)::count,status
    real(c_double)::lo,hi,ds,step,mark,width,x,l0,l1
    integer::n,i,j,k,ng
    grid=0;hvals=0;count=0;status=1
    if(samples<33.or.samples>1000000.or.nb<0.or.cap<4)return
    if(.not.all(ieee_is_finite([hstart,hsurface,hbegin,hend])))return
    if(.not.all(ieee_is_finite(breaks)))return
    if(.not.(hstart>=hbegin.and.hbegin>hend.and.hend>=hsurface.and.hsurface>=0))return
    if(nb>1)then
      if(any(breaks(2:)<=breaks(:nb-1)))return
    endif
    lo=sqrt(hstart-hbegin);hi=sqrt(hstart-hend)
    ds=sqrt(hstart-hsurface)/(samples-1)
    if(ds<=0.or.hi<=lo)return
    n=max(33,int((hi-lo)/ds)+1)
    if(n>cap)return
    step=(hi-lo)/(n-1)
    do i=1,n
      grid(i)=lo+(i-1)*step
    enddo
    grid(n)=hi;count=n
    do i=1,nb
      if(breaks(i)<=hend.or.breaks(i)>=hbegin)cycle
      mark=sqrt(hstart-breaks(i))
      width=min(.01_c_double*ds,max(1.e-10_c_double,2.e-12_c_double/max(mark,1.e-4_c_double)))
      do j=-1,1
        x=mark+j*width
        if(x<=lo.or.x>=hi)cycle
        if(count==cap)goto 900
        count=count+1;grid(count)=x
      enddo
    enddo
    if(extras/=0.and.hsurface>0)then
      ng=max(1025,n/2);l0=log10(hsurface);l1=log10(hbegin)
      step=(l1-l0)/(ng-1)
      ! Endpoints are already included exactly; pow(log10(h)) may drift
      ! by one ulp and introduce a spurious duplicate-pressure sample.
      do i=2,ng-1
        x=sqrt(max(0._c_double,hstart-cpow(10._c_double,l0+(i-1)*step)))
        if(x<=lo.or.x>=hi)cycle
        if(count==cap)goto 900
        count=count+1;grid(count)=x
      enddo
    endif
    call sort(grid,1,count)
    k=1
    do i=2,count
      if(grid(i)<=grid(k))cycle
      k=k+1;grid(k)=grid(i)
    enddo
    count=k
    if(count<4)goto 900
    do i=1,count
      hvals(i)=hstart-grid(i)*grid(i)
    enddo
    hvals(1)=hbegin;hvals(count)=hend
    status=0
    return
900 grid=0;hvals=0;count=0;status=2
  end subroutine
end module
