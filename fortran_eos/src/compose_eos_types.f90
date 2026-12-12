module compose_eos_types
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  integer, parameter, public :: wp=real64
  type, public :: eos_data_t
    integer :: n=0, il=1, iT=1, iYq=1, inb_start=1, nadd=0
    real(wp) :: mn=939._wp, mp=939._wp, temperature_mev=0._wp, charge_fraction_grid=0._wp
    logical :: composition_file_present=.false., composition_available=.false., beta_equilibrated=.false.
    !--- M10 generic CompOSE axes -------------------------------------------
    ! Full T and Yq axis storage: the grid values and their index bounds.
    ! nT and nYq are the axis lengths; t_first/t_last and yq_first/yq_last are
    ! the declared first/last index labels (CompOSE allows 0-based or 1-based).
    ! The cold slice selection is recorded in selected_iT and selected_iYq,
    ! which are the actual iT/iYq labels used in the thermo rows (may differ
    ! from t_first when the source uses a different index convention).
    integer :: nT=0, nYq=0, t_first=0, t_last=-1, yq_first=0, yq_last=-1
    integer :: selected_iT=0, selected_iYq=0
    !--- E390-10B phase 1: full multidim tensor view -------------------------
    ! nadd_max: the declared maximum extra-quantity count across all cells
    !   (0 when the table is Nadd=0; 1 for the current cold-slice cohort).
    ! q_full(nT,nYq,7,n): the full thermo tensor (7 quantities per cell),
    !   opt-in. Unallocated by default: a reader that only needs the cold slice
    !   (the current EOS390 production path) never allocates it, so M3-M6 and
    !   the app commands keep working unchanged. select_slice materializes the
    !   selected (iT,iYq) cell into the 1D q(7,n)/q_extra(n) surface.
    ! q_extra_full(nadd_max,nT,nYq,n): per-cell extra quantities; unallocated by
    !   default and only allocated when the table is genuinely multidim + a
    !   caller requests the full view.
    ! The existing q(7,n), q_extra(n), nadd fields remain and continue to hold
    !   the selected slice (the cold slice by default). See select_slice.
    integer :: nadd_max=0
    real(wp), allocatable :: q_full(:,:,:,:), q_extra_full(:,:,:,:)
    real(wp), allocatable :: t_axis(:), yq_axis(:)
    real(wp), allocatable :: nb(:), q(:,:), q_extra(:)
    integer, allocatable :: iphase(:)
    real(wp), allocatable :: yn(:), yp(:), ye(:), ymu(:), abar(:), zbar(:), yh(:)
    !--- M2A per-row presence masks (zero != missing) -----------------------
    ! row_status: 0=NOT_AVAILABLE (no compo row), 1=PARTIAL (some required field
    !   missing), 2=CHECKED (all required fields present and in physical range),
    !   3=FAIL (present but out of range or C3/C4 violated).
    ! *_present: per-row logical, .true. iff the particle-id/group field was
    !   explicitly written in the eos.compo row (so a written zero is .true.,
    !   a missing entry is .false.). This is the zero-vs-missing distinction.
    ! c3_applicable: per-row, .true. iff the complete baryon inventory needed
    !   for Yn+Yp+Yh=1 is present (Yn, Yp, and the group baryon fraction Yh).
    ! c4_applicable: per-row, .true. iff the complete charge inventory needed
    !   for Yp+(Z/A)Yh=Ye+Ymu is present (Yp, Abar>0 with Zbar, Yh, Ye, Ymu).
    integer, allocatable :: row_status(:)
    logical, allocatable :: yn_present(:), yp_present(:), ye_present(:), ymu_present(:)
    logical, allocatable :: abar_present(:), zbar_present(:), yh_present(:)
    logical, allocatable :: c3_applicable(:), c4_applicable(:)
  end type eos_data_t
  public :: allocate_eos, validate_eos, eos_pressure, eos_energy, eos_mu_b, eos_mu_q, eos_mu_l, eos_free_energy, select_slice
contains
  subroutine allocate_eos(eos,n)
    type(eos_data_t),intent(inout)::eos
    integer,intent(in)::n
    if(allocated(eos%nb)) deallocate(eos%nb)
    if(allocated(eos%q)) deallocate(eos%q)
    if(allocated(eos%q_extra)) deallocate(eos%q_extra)
    ! E390-10B phase 1: the full multidim tensors are opt-in and unallocated by
    ! default. Deallocate them if a caller previously allocated them so
    ! allocate_eos never leaves a stale tensor bound to the new 1D slice.
    if(allocated(eos%q_full)) deallocate(eos%q_full)
    if(allocated(eos%q_extra_full)) deallocate(eos%q_extra_full)
    if(allocated(eos%iphase)) deallocate(eos%iphase)
    if(allocated(eos%yn)) deallocate(eos%yn)
    if(allocated(eos%yp)) deallocate(eos%yp)
    if(allocated(eos%ye)) deallocate(eos%ye)
    if(allocated(eos%ymu)) deallocate(eos%ymu)
    if(allocated(eos%abar)) deallocate(eos%abar)
    if(allocated(eos%zbar)) deallocate(eos%zbar)
    if(allocated(eos%yh)) deallocate(eos%yh)
    if(allocated(eos%row_status)) deallocate(eos%row_status)
    if(allocated(eos%yn_present)) deallocate(eos%yn_present)
    if(allocated(eos%yp_present)) deallocate(eos%yp_present)
    if(allocated(eos%ye_present)) deallocate(eos%ye_present)
    if(allocated(eos%ymu_present)) deallocate(eos%ymu_present)
    if(allocated(eos%abar_present)) deallocate(eos%abar_present)
    if(allocated(eos%zbar_present)) deallocate(eos%zbar_present)
    if(allocated(eos%yh_present)) deallocate(eos%yh_present)
    if(allocated(eos%c3_applicable)) deallocate(eos%c3_applicable)
    if(allocated(eos%c4_applicable)) deallocate(eos%c4_applicable)
    ! M10 axes (t_axis/yq_axis) are intentionally NOT deallocated here: they
    ! are populated by read_compose BEFORE allocate_eos is called, and must
    ! survive so the cold-slice selection is recorded on the resulting eos.
    eos%n=n
    allocate(eos%nb(n),eos%q(7,n),eos%q_extra(n),eos%iphase(n))
    allocate(eos%yn(n),eos%yp(n),eos%ye(n),eos%ymu(n),eos%abar(n),eos%zbar(n),eos%yh(n))
    allocate(eos%row_status(n))
    allocate(eos%yn_present(n),eos%yp_present(n),eos%ye_present(n),eos%ymu_present(n))
    allocate(eos%abar_present(n),eos%zbar_present(n),eos%yh_present(n))
    allocate(eos%c3_applicable(n),eos%c4_applicable(n))
    eos%nb=0._wp; eos%q=0._wp; eos%q_extra=0._wp; eos%iphase=0
    eos%yn=0._wp; eos%yp=0._wp; eos%ye=0._wp; eos%ymu=0._wp
    eos%abar=0._wp; eos%zbar=0._wp; eos%yh=0._wp
    ! M2A defaults: no compo row yet (NOT_AVAILABLE), nothing present, C3/C4 not applicable.
    eos%row_status=0
    eos%yn_present=.false.; eos%yp_present=.false.; eos%ye_present=.false.; eos%ymu_present=.false.
    eos%abar_present=.false.; eos%zbar_present=.false.; eos%yh_present=.false.
    eos%c3_applicable=.false.; eos%c4_applicable=.false.
  end subroutine allocate_eos

  subroutine validate_eos(eos,ok,message)
    type(eos_data_t),intent(in)::eos
    logical,intent(out)::ok
    character(len=*),intent(out)::message
    integer::i
    ok=.false.; message='EOS arrays are not allocated'
    if(eos%n<3) then
      message='EOS requires at least three density points';return
    endif
    if(.not.allocated(eos%nb).or..not.allocated(eos%q)) return
    if(size(eos%nb)/=eos%n.or.any(shape(eos%q)/=[7,eos%n])) then
      message='EOS array shapes are inconsistent';return
    endif
    if(.not.all(ieee_finite(eos%nb)).or..not.all(ieee_finite(eos%q))) then
      message='EOS primary arrays contain nonfinite values';return
    endif
    if(any(eos%nb<=0._wp).or.any(eos%nb(2:)<=eos%nb(:eos%n-1))) then
      message='EOS density grid must be positive and strictly increasing';return
    endif
    if(eos%mn<=0._wp.or.eos%mp<=0._wp.or..not.ieee_finite(eos%mn+eos%mp)) then
      message='invalid nucleon masses';return
    endif
    do i=1,eos%n
      if(eos%q(1,i)*eos%nb(i)<=0._wp) then
        message='nonpositive pressure encountered';return
      endif
    enddo
    ok=.true.;message='ok'
  end subroutine validate_eos

  pure function eos_pressure(eos) result(p)
    type(eos_data_t),intent(in)::eos
    real(wp)::p(eos%n)
    p=eos%q(1,:)*eos%nb
  end function
  pure function eos_mu_b(eos) result(mu)
    type(eos_data_t),intent(in)::eos
    real(wp)::mu(eos%n)
    mu=(eos%q(3,:)+1._wp)*eos%mn
  end function
  pure function eos_mu_q(eos) result(mu)
    type(eos_data_t),intent(in)::eos
    real(wp)::mu(eos%n)
    mu=eos%q(4,:)*eos%mn
  end function
  pure function eos_mu_l(eos) result(mu)
    type(eos_data_t),intent(in)::eos
    real(wp)::mu(eos%n)
    mu=eos%q(5,:)*eos%mn
  end function
  pure function eos_free_energy(eos) result(f)
    type(eos_data_t),intent(in)::eos
    real(wp)::f(eos%n)
    f=(eos%q(6,:)+1._wp)*eos%mn
  end function
  pure function eos_energy(eos) result(e)
    type(eos_data_t),intent(in)::eos
    real(wp)::e(eos%n)
    e=eos%nb*(eos%q(7,:)+1._wp)*eos%mn
  end function
  pure elemental logical function ieee_finite(x)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real(wp),intent(in)::x
    ieee_finite=ieee_is_finite(x)
  end function

  ! Storage positions are 1-based. Preserve the actual thermo row labels,
  ! including singleton aliases (e.g. grid origin 0, thermo row label 1).
  subroutine resolve_slice_axis(values,count,first,last,selected,label,scalar,target,current,new_label,value,status)
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    real(wp),allocatable,intent(in)::values(:)
    integer,intent(in)::count,first,last,selected,label,target
    real(wp),intent(in)::scalar
    integer,intent(out)::current,new_label
    real(wp),intent(out)::value
    character(len=*),intent(out)::status
    integer::nv
    status='invalid slice axis metadata'
    nv=0
    if(allocated(values)) nv=size(values)
    if(nv>0)then
      if(nv/=count)return
      if(.not.all(ieee_finite(values)))return
    endif
    if(last>=first)then
      if(last-first+1/=count.or.selected/=label)return
    endif
    if(count==1)then
      if(.not.ieee_finite(scalar))return
      if(nv==1)then
        if(values(1)/=scalar)return
      endif
      current=1;new_label=label;value=scalar
    else if(last>=first)then
      if(selected<first.or.selected>last.or..not.ieee_finite(scalar))return
      current=selected-first+1;new_label=first+(target-1)
      if(nv==0)then
        status='missing physical coordinate for requested slice'
        if(target/=current)return
        value=scalar
      else
        if(any(values(2:)<=values(:count-1)))return
        if(values(current)/=scalar)return
        value=values(target)
      endif
    else
      ! Legacy synthetic tensors lack both labels and coordinates. They
      ! support index-only access; a changed coordinate is unknown.
      if(nv>0.or.selected<0.or.selected>count)return
      current=max(1,selected);new_label=target;value=scalar
      if(current/=target)value=ieee_value(0._wp,ieee_quiet_nan)
    endif
    status='ok'
  end subroutine resolve_slice_axis

  logical function has_slice_composition(eos) result(present)
    type(eos_data_t),intent(in)::eos
    present=eos%composition_file_present.or.eos%composition_available
    if(allocated(eos%iphase))present=present.or.any(eos%iphase/=0)
    if(allocated(eos%row_status))present=present.or.any(eos%row_status/=0)
    if(allocated(eos%yn_present))present=present.or.any(eos%yn_present)
    if(allocated(eos%yp_present))present=present.or.any(eos%yp_present)
    if(allocated(eos%ye_present))present=present.or.any(eos%ye_present)
    if(allocated(eos%ymu_present))present=present.or.any(eos%ymu_present)
    if(allocated(eos%abar_present))present=present.or.any(eos%abar_present)
    if(allocated(eos%zbar_present))present=present.or.any(eos%zbar_present)
    if(allocated(eos%yh_present))present=present.or.any(eos%yh_present)
    if(allocated(eos%c3_applicable))present=present.or.any(eos%c3_applicable)
    if(allocated(eos%c4_applicable))present=present.or.any(eos%c4_applicable)
  end function has_slice_composition

  ! Validate the entire target before modifying the in-place 1D view.
  subroutine select_slice(eos,iT,iYq,status)
    type(eos_data_t),intent(inout)::eos
    integer,intent(in)::iT,iYq
    character(len=*),intent(out)::status
    integer::n,old_t,old_y,label_t,label_y
    real(wp)::temperature,charge
    status='q_full not allocated'
    if(.not.allocated(eos%q_full))return
    n=eos%n
    if(n<1)then;status='eos%n must be >= 1';return;endif
    status='iT/iYq out of range'
    if(iT<1.or.iT>eos%nT.or.iYq<1.or.iYq>eos%nYq)return
    call resolve_slice_axis(eos%t_axis,eos%nT,eos%t_first,eos%t_last,eos%selected_iT,eos%iT, &
      eos%temperature_mev,iT,old_t,label_t,temperature,status)
    if(status/='ok')return
    call resolve_slice_axis(eos%yq_axis,eos%nYq,eos%yq_first,eos%yq_last,eos%selected_iYq,eos%iYq, &
      eos%charge_fraction_grid,iYq,old_y,label_y,charge,status)
    if(status/='ok')return
    if(iT/=old_t.or.iYq/=old_y)then
      status='composition is materialized only for the original slice'
      if(has_slice_composition(eos))return
    endif
    status='q_full cell shape mismatch'
    if(any(shape(eos%q_full)/=[eos%nT,eos%nYq,7,n]))return
    status='q surface not allocated to (7,n)'
    if(.not.allocated(eos%q))return
    if(any(shape(eos%q)/=[7,n]))return
    status='nonfinite thermodynamic cell'
    if(.not.all(ieee_finite(eos%q_full(iT,iYq,:,:))))return
    status='q_extra surface not allocated to eos%n'
    if(.not.allocated(eos%q_extra))return
    if(size(eos%q_extra)/=n)return
    status='q_extra_full cell shape mismatch'
    if(eos%nadd<0.or.eos%nadd>eos%nadd_max)return
    if(eos%nadd_max>0.and..not.allocated(eos%q_extra_full))return
    if(allocated(eos%q_extra_full))then
      if(any(shape(eos%q_extra_full)/=[eos%nadd_max,eos%nT,eos%nYq,n]))return
      status='nonfinite extra cell'
      if(.not.all(ieee_finite(eos%q_extra_full(:,iT,iYq,:))))return
    endif

    eos%q=eos%q_full(iT,iYq,:,:)
    eos%q_extra=0._wp
    if(eos%nadd>0)eos%q_extra=eos%q_extra_full(1,iT,iYq,:)
    eos%iT=label_t;eos%selected_iT=label_t
    eos%iYq=label_y;eos%selected_iYq=label_y
    eos%temperature_mev=temperature;eos%charge_fraction_grid=charge
    eos%beta_equilibrated=maxval(abs(eos%q(5,:)))<1.e-8_wp
    status='ok'
  end subroutine select_slice
end module compose_eos_types
