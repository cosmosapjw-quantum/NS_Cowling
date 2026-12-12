"""Check tensor-cell identity, including failures of native in-place selection."""
from pathlib import Path
import subprocess

import numpy as np
import pytest

from compose_eos import EOSData, select_slice


def tensor():
    n = 3
    q = np.zeros((2, 3, 7, n))
    q[:, :, 0] = np.arange(1., 7.).reshape(2, 3, 1)
    q[1, 2, 4, -1] = 1.e-8  # native read_compose uses a strict < threshold
    extra = np.arange(2 * 2 * 3 * n, dtype=float).reshape(2, 2, 3, n)
    return EOSData(
        nb=np.array([.05, .06, .08]), mn=939., mp=938.,
        **{f"Q{i+1}": q[0, 0, i].copy() for i in range(7)},
        **{k: np.zeros(n) for k in ("Yn", "Yp", "Ye", "Ymu", "Aav", "Zav", "Yh")},
        Iphase=np.zeros(n, dtype=int), beta_equilibrated=True,
        nT=2, t_first=7, t_last=8, selected_iT=7, iT=7,
        nYq=3, yq_first=0, yq_last=2, selected_iYq=0, iYq=0,
        t_axis=np.array([0., 5.]), yq_axis=np.array([.01, .05, .1]),
        temperature_mev=0., charge_fraction_grid=.01,
        q_extra_count=2, nadd_max=2, q_extra=extra[0, 0, 0].copy(),
        q_full=q, q_extra_full=extra,
    )


def test_selected_cell_roundtrip_uses_source_labels_and_physical_coordinates(tmp_path):
    original = tensor()
    warm = select_slice(original, 2, 3)
    assert warm.iT == warm.selected_iT == 8
    assert warm.iYq == warm.selected_iYq == 2
    assert (warm.temperature_mev, warm.charge_fraction_grid) == (5., .1)
    assert not warm.beta_equilibrated
    np.testing.assert_array_equal(warm.Q1, [6., 6., 6.])
    np.testing.assert_array_equal(warm.q_extra, original.q_extra_full[0, 1, 2])
    warm.write_internal_directory(tmp_path)
    again = EOSData.from_internal_directory(tmp_path)
    np.testing.assert_array_equal(again.q_extra_full, original.q_extra_full)
    assert (again.iT, again.iYq, again.temperature_mev, again.charge_fraction_grid) == (8, 2, 5., .1)
    cold = select_slice(again, 1, 1)
    assert cold.beta_equilibrated and cold.temperature_mev == 0.
    assert cold.iYq == 0 and original.iT == 7 and original.beta_equilibrated


@pytest.mark.parametrize("component", ["composition_file_present", "Yn_present", "Iphase", "row_status"])
def test_nonfirst_materialized_composition_cannot_follow_a_different_cell(component):
    data = tensor()
    data.iT = data.selected_iT = 8
    data.iYq = data.selected_iYq = 2
    data.temperature_mev, data.charge_fraction_grid = 5., .1
    for j in range(7):
        setattr(data, f"Q{j+1}", data.q_full[1, 2, j].copy())
    data.q_extra = data.q_extra_full[0, 1, 2].copy()
    if component == "composition_file_present":
        data.composition_file_present = True
    else:
        getattr(data, component)[1] = 1
    with pytest.raises(ValueError, match="composition is materialized only"):
        select_slice(data, 1, 1)
    same = select_slice(data, 2, 3)
    np.testing.assert_array_equal(getattr(same, component), getattr(data, component))


def test_singleton_row_alias_survives_selection():
    data = tensor()
    data.nT, data.t_first, data.t_last = 1, 0, 0
    data.iT = data.selected_iT = 1
    data.t_axis = data.t_axis[:1]
    data.q_full = data.q_full[:1]
    data.q_extra_full = data.q_extra_full[:, :1]
    assert select_slice(data, 1, 2).iT == 1
    data.iT = data.selected_iT = data.t_first = data.t_last = 7
    assert select_slice(data, 1, 2).iT == 7


def test_absent_coordinates_never_reuse_a_previous_temperature():
    data = tensor()
    data.t_axis = np.empty(0)
    assert select_slice(data, 1, 2).temperature_mev == 0.
    with pytest.raises(ValueError, match="coordinate"):
        select_slice(data, 2, 2)
    # A historical unlabelled tensor allows index-only access.
    data.t_first, data.t_last = 0, -1
    data.selected_iT, data.iT = 0, 1
    assert np.isnan(select_slice(data, 2, 2).temperature_mev)


@pytest.mark.parametrize("fault", ["missing_extra", "bad_extra", "bad_q5", "stale_axis"])
def test_invalid_cell_or_axes_rejected_before_selection(fault):
    data = tensor()
    if fault == "missing_extra":
        data.q_extra_full = np.empty(0)
    elif fault == "bad_extra":
        data.q_extra_full[-1, 1, 2, 0] = np.inf
    elif fault == "bad_q5":
        data.q_full[1, 2, 4, 0] = np.nan
    else:
        data.temperature_mev = 5.
    with pytest.raises(ValueError):
        select_slice(data, 2, 3)
    assert data.iT == 7 and np.all(data.Q1 == 1.)


def test_native_select_slice_is_atomic_and_keeps_source_identity(tmp_path):
    source = Path(__file__).resolve().parents[2] / "fortran_eos/src/compose_eos_types.f90"
    probe = tmp_path / "probe.f90"
    probe.write_text("""
program probe
  use compose_eos_types
  implicit none
  type(eos_data_t) :: e
  character(256) :: status
  call allocate_eos(e,3)
  e%nT=2; e%nYq=3; e%nadd=2; e%nadd_max=2
  e%t_first=7; e%t_last=8; e%selected_iT=7; e%iT=7
  e%yq_first=0; e%yq_last=2; e%selected_iYq=0; e%iYq=0
  e%t_axis=[0._wp,5._wp]; e%yq_axis=[.01_wp,.05_wp,.1_wp]
  e%charge_fraction_grid=.01_wp; e%beta_equilibrated=.true.
  allocate(e%q_full(2,3,7,3),e%q_extra_full(2,2,3,2))
  e%q_full=0._wp; e%q_full(2,3,1,:)=6._wp; e%q_full(2,3,5,3)=1.e-8_wp
  e%q_extra=11._wp
  call select_slice(e,2,3,status)
  if(status=='ok'.or.any(e%q/=0._wp).or.any(e%q_extra/=11._wp)) error stop 'non-atomic failure'
  deallocate(e%q_extra_full)
  call select_slice(e,2,3,status)
  if(status=='ok'.or.any(e%q/=0._wp)) error stop 'lost extras'
  allocate(e%q_extra_full(2,2,3,3))
  e%q_extra_full=0._wp; e%q_extra_full(1,2,3,:)=42._wp
  call select_slice(e,2,3,status)
  if(status/='ok') error stop 'valid selection rejected'
  if(e%iT/=8.or.e%selected_iT/=8.or.e%iYq/=2.or.e%selected_iYq/=2) error stop 'row labels'
  if(e%temperature_mev/=5._wp.or.e%charge_fraction_grid/=.1_wp) error stop 'axis coordinates'
  if(e%beta_equilibrated.or.any(e%q(1,:)/=6._wp).or.any(e%q_extra/=42._wp)) error stop 'cell'
  e%yn_present(2)=.true.
  call select_slice(e,1,1,status)
  if(status=='ok'.or.e%iT/=8.or.any(e%q(1,:)/=6._wp)) error stop 'stale mask'
  e%composition_file_present=.true.
  call select_slice(e,2,3,status)
  if(status/='ok') error stop 'same cell rejected'
  e%composition_file_present=.false.; e%yn_present=.false.
  deallocate(e%q_extra)
  call select_slice(e,1,1,status)
  if(status=='ok'.or.e%iT/=8) error stop 'missing extra surface'
  deallocate(e%q)
  call select_slice(e,1,1,status)
  if(status=='ok'.or.e%iT/=8) error stop 'missing thermo surface'
end program
""")
    exe = tmp_path / "probe"
    subprocess.run(["gfortran", "-std=f2018", "-fcheck=all", "-ffree-line-length-none",
                    str(source), str(probe), "-o", str(exe)], cwd=tmp_path, check=True)
    subprocess.run([str(exe)], cwd=tmp_path, check=True)
