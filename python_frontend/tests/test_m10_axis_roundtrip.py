"""EOS-10 regression: M10 axis metadata must round-trip losslessly through the
internal-directory (write_internal_directory -> from_internal_directory) and
through copy().

The Fortran reader already stores the full T/Yq axes and their declared index
bounds on eos_data_t (compose_eos_io.f90: nT, nYq, t_first, t_last, yq_first,
yq_last, selected_iT, selected_iYq, t_axis, yq_axis), and the Python EOSData
dataclass has the corresponding fields. But the internal-directory round-trip
(write_internal_directory / from_internal_directory) and copy() previously
dropped these fields, so a read -> write -> read round-trip lost the generic
CompOSE axis layout. This is the EOS-10 acceptance criterion "T/nB/Yq axes
and index bounds preserved" + "lossless round-trip".

This test does NOT exercise the native Fortran read (that is covered by
test_m10_generic_axes.py); it exercises the Python internal-directory
serialization path directly, which is the lossless-round-trip gate.
"""
import sys
from pathlib import Path
import numpy as np
import csv
import subprocess
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python_frontend"))
from compose_eos import EOSData  # noqa: E402


def _make_eos_with_m10_axes(n: int = 4) -> EOSData:
    """Build a minimal EOSData populated with non-trivial M10 axis metadata
    (the kind a native read of a 1-based cold slice would produce)."""
    nb = np.linspace(0.05, 0.05 + 0.001 * (n - 1), n)
    q = 1.0e-3 + 1.0e-5 * np.arange(n)
    eos = EOSData(
        nb=nb, mn=939.0, mp=939.0,
        Q1=q, Q2=np.zeros(n), Q3=np.zeros(n), Q4=np.zeros(n),
        Q5=np.zeros(n), Q6=np.zeros(n), Q7=np.zeros(n),
        q_extra=np.zeros(n), Iphase=np.zeros(n, dtype=int),
        Yn=np.zeros(n), Yp=np.zeros(n), Ye=np.zeros(n), Ymu=np.zeros(n),
        Aav=np.zeros(n), Zav=np.zeros(n), Yh=np.zeros(n),
        Il=1, iT=1, iYq=2, inb_start=1,
        temperature_mev=0.0, charge_fraction_grid=0.05, q_extra_count=0,
        composition_file_present=False, composition_available=False,
        beta_equilibrated=False,
        # M10 generic axes: a single cold-T=0 slice declared 1..1, plus a
        # 3-point Yq axis with only its Yq=0.05 selected slice materialized.
        nT=1, nYq=3,
        t_first=1, t_last=1, yq_first=1, yq_last=3,
        selected_iT=1, selected_iYq=2,
        t_axis=np.array([0.0]),
        yq_axis=np.array([0.0, 0.05, 0.1]),
    )
    return eos


def test_m10_axis_metadata_round_trips_through_internal_directory(tmp_path):
    """write_internal_directory -> from_internal_directory must preserve the
    M10 axis scalar fields (nT, nYq, t_first, t_last, yq_first, yq_last,
    selected_iT, selected_iYq) and the axis arrays (t_axis, yq_axis)."""
    eos = _make_eos_with_m10_axes()
    eos.write_internal_directory(tmp_path)
    again = EOSData.from_internal_directory(tmp_path)
    assert again.nT == eos.nT, f"nT lost: {again.nT} != {eos.nT}"
    assert again.nYq == eos.nYq, f"nYq lost: {again.nYq} != {eos.nYq}"
    assert again.t_first == eos.t_first, f"t_first lost: {again.t_first} != {eos.t_first}"
    assert again.t_last == eos.t_last, f"t_last lost: {again.t_last} != {eos.t_last}"
    assert again.yq_first == eos.yq_first, f"yq_first lost"
    assert again.yq_last == eos.yq_last, f"yq_last lost"
    assert again.selected_iT == eos.selected_iT, f"selected_iT lost"
    assert again.selected_iYq == eos.selected_iYq, f"selected_iYq lost"
    np.testing.assert_array_equal(again.t_axis, eos.t_axis, err_msg="t_axis lost")
    np.testing.assert_array_equal(again.yq_axis, eos.yq_axis, err_msg="yq_axis lost")


def test_m10_axis_metadata_round_trips_through_copy():
    """copy() must preserve the M10 axis scalar fields and arrays."""
    eos = _make_eos_with_m10_axes()
    cp = eos.copy()
    assert cp.nT == eos.nT
    assert cp.nYq == eos.nYq
    assert cp.t_first == eos.t_first
    assert cp.t_last == eos.t_last
    assert cp.yq_first == eos.yq_first
    assert cp.yq_last == eos.yq_last
    assert cp.selected_iT == eos.selected_iT
    assert cp.selected_iYq == eos.selected_iYq
    np.testing.assert_array_equal(cp.t_axis, eos.t_axis)
    np.testing.assert_array_equal(cp.yq_axis, eos.yq_axis)


def test_m10_double_round_trip_is_stable(tmp_path):
    """A second round-trip must reproduce the first exactly (idempotent)."""
    eos = _make_eos_with_m10_axes()
    eos.write_internal_directory(tmp_path / "a")
    first = EOSData.from_internal_directory(tmp_path / "a")
    first.write_internal_directory(tmp_path / "b")
    second = EOSData.from_internal_directory(tmp_path / "b")
    for fld in ("nT", "nYq", "t_first", "t_last", "yq_first", "yq_last",
                "selected_iT", "selected_iYq"):
        assert getattr(second, fld) == getattr(first, fld), f"{fld} drifted on 2nd round-trip"
    np.testing.assert_array_equal(second.t_axis, first.t_axis)
    np.testing.assert_array_equal(second.yq_axis, first.yq_axis)


@pytest.fixture(scope="module")
def native_internal_io(tmp_path_factory):
    """Compile the actual shared I/O modules; no numerical stand-in."""
    root = Path(__file__).resolve().parents[2]
    out = tmp_path_factory.mktemp("native_internal_io")
    harness = out / "roundtrip.f90"
    harness.write_text("""
program roundtrip
  use compose_eos_types
  use compose_eos_io
  implicit none
  type(eos_data_t) :: eos
  character(len=4096) :: src,dst,status
  call get_command_argument(1,src)
  call get_command_argument(2,dst)
  call read_internal_csv(trim(src)//'/eos_data.csv',trim(src)//'/eos_data.nml',eos,status)
  call check(status)
  write(*,'(a,l1)') 'q_full_allocated=',allocated(eos%q_full)
  write(*,'(a,l1)') 'q_extra_full_allocated=',allocated(eos%q_extra_full)
  call write_internal_csv(trim(dst)//'/eos_data.csv',eos,status)
  call check(status)
  call write_metadata(trim(dst)//'/eos_data.nml',eos,status)
  call check(status)
contains
  subroutine check(status)
    character(len=*),intent(in)::status
    if(status/='ok')then
      write(*,'(a)') trim(status)
      stop 2
    endif
  end subroutine check
end program roundtrip
""")
    exe = out / "roundtrip"
    subprocess.run([
        "gfortran", "-O0", "-fcheck=all", "-ffree-line-length-none",
        "-J", str(out), "-I", str(out),
        str(root / "fortran_eos/src/compose_eos_types.f90"),
        str(root / "fortran_eos/src/compose_eos_io.f90"),
        str(harness), "-o", str(exe),
    ], check=True, capture_output=True, text=True)
    return exe


def _native_roundtrip(exe, src, dst):
    dst.mkdir()
    return subprocess.run([str(exe), str(src), str(dst)],
                          capture_output=True, text=True)


@pytest.mark.parametrize("nadd", [0, 1])
def test_partial_axis_native_roundtrip_has_no_invented_tensor(tmp_path, native_internal_io, nadd):
    eos = _make_eos_with_m10_axes()
    eos.q_extra_count = eos.nadd_max = nadd
    if nadd:
        eos.q_extra = np.linspace(.2, .3, eos.n)
    eos.write_internal_directory(tmp_path / "source")
    result = _native_roundtrip(native_internal_io, tmp_path / "source", tmp_path / "native")
    assert result.returncode == 0, result.stdout + result.stderr
    assert "q_full_allocated=F" in result.stdout
    assert "q_extra_full_allocated=F" in result.stdout
    back = EOSData.from_internal_directory(tmp_path / "native")
    np.testing.assert_array_equal(back.yq_axis, eos.yq_axis)
    np.testing.assert_array_equal(back.Q1, eos.Q1)
    np.testing.assert_array_equal(back.q_extra, eos.q_extra)
    assert back.iYq == back.selected_iYq == 2
    assert back.charge_fraction_grid == .05
    assert back.q_full.size == back.q_extra_full.size == 0
    with (tmp_path / "native/eos_data.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == eos.n
    assert "iy_local" not in rows[0]


@pytest.mark.parametrize("nadd", [0, 1])
def test_legacy_unknown_axis_stays_unknown_selected_slice(tmp_path, native_internal_io, nadd):
    eos = _make_eos_with_m10_axes()
    eos.q_extra_count = eos.nadd_max = nadd
    eos.write_internal_directory(tmp_path / "source")
    path = tmp_path / "source/eos_data.nml"
    path.write_text(path.read_text().split("&axis_values")[0])
    back = EOSData.from_internal_directory(tmp_path / "source")
    assert back.yq_axis.size == back.q_full.size == back.q_extra_full.size == 0
    result = _native_roundtrip(native_internal_io, tmp_path / "source", tmp_path / "native")
    assert result.returncode == 0, result.stdout + result.stderr
    assert "q_full_allocated=F" in result.stdout
    again = EOSData.from_internal_directory(tmp_path / "native")
    assert again.yq_axis.size == again.q_full.size == again.q_extra_full.size == 0


@pytest.mark.parametrize("first", [0, 4])
@pytest.mark.parametrize("nT", [1, 2])
def test_full_tensor_preserves_selected_cell_and_labels(tmp_path, native_internal_io, first, nT):
    eos = _make_eos_with_m10_axes()
    eos.yq_first, eos.yq_last = first, first + 2
    eos.iYq = eos.selected_iYq = first + 1
    eos.nT = nT
    eos.t_axis = np.array([0., 5.])[:nT]
    eos.t_first, eos.t_last = 3, 3 + nT - 1
    eos.iT = eos.selected_iT = eos.t_last
    eos.temperature_mev = eos.t_axis[-1]
    eos.q_full = np.arange(nT * 3 * 7 * eos.n, dtype=float).reshape(nT, 3, 7, eos.n)
    if nT > 1:
        eos.nadd_max = eos.q_extra_count = 2
        eos.q_extra_full = np.arange(2 * nT * 3 * eos.n, dtype=float).reshape(2, nT, 3, eos.n) + .25
        eos.q_extra = eos.q_extra_full[0, nT-1, 1].copy()
    eos.composition_file_present = eos.composition_available = True
    eos.Iphase[:] = 2
    eos.Yn[:] = .8
    eos.Yn_present[:] = True
    eos.row_status[:] = 1
    for i in range(7):
        setattr(eos, f"Q{i+1}", eos.q_full[nT-1, 1, i].copy())
    eos.write_internal_directory(tmp_path / "source")
    result = _native_roundtrip(native_internal_io, tmp_path / "source", tmp_path / "native")
    assert result.returncode == 0, result.stdout + result.stderr
    back = EOSData.from_internal_directory(tmp_path / "native")
    np.testing.assert_array_equal(back.q_full, eos.q_full)
    np.testing.assert_array_equal(back.Q1, eos.Q1)
    np.testing.assert_array_equal(back.yq_axis, eos.yq_axis)
    assert back.iYq == back.selected_iYq == first + 1
    np.testing.assert_array_equal(back.q_extra, eos.q_extra)
    np.testing.assert_array_equal(back.q_extra_full, eos.q_extra_full)
    assert back.q_extra_count == back.nadd_max == eos.nadd_max
    assert back.iT == back.selected_iT == eos.iT
    assert back.temperature_mev == eos.temperature_mev
    assert back.charge_fraction_grid == eos.charge_fraction_grid
    np.testing.assert_array_equal(back.t_axis, eos.t_axis)
    np.testing.assert_array_equal(back.Iphase, eos.Iphase)
    np.testing.assert_array_equal(back.Yn, eos.Yn)
    np.testing.assert_array_equal(back.Yn_present, eos.Yn_present)


@pytest.mark.parametrize("field,value", [
    ("yq_axis", np.array([0., .05])),
    ("yq_axis", np.array([[0., .05, .1]])),
    ("yq_axis", np.array([0., np.nan, .1])),
    ("yq_axis", np.array([0., .05, np.inf])),
    ("yq_axis", np.array([0., .05, .05])),
    ("yq_axis", np.array([.1, .05, 0.])),
    ("yq_last", 4),
    ("selected_iYq", 3),
    ("charge_fraction_grid", 0.),
])
def test_invalid_explicit_axis_is_rejected_before_export(tmp_path, field, value):
    eos = _make_eos_with_m10_axes()
    setattr(eos, field, value)
    with pytest.raises(ValueError, match="axis"):
        eos.write_internal_directory(tmp_path)


@pytest.mark.parametrize("old,new", [
    ("yq_count=3", "yq_count=2"),
    ("axis_values_version=1", "axis_values_version=2"),
    (" yq_values(2)=5.00000000000000028e-02", ""),
    (" yq_values(2)=5.00000000000000028e-02",
     " yq_values(2)=5.00000000000000028e-02\n yq_values(2)=5.00000000000000028e-02"),
    ("yq_values(2)=5.00000000000000028e-02", "yq_values(2)=NaN"),
    ("yq_values(2)=5.00000000000000028e-02", "yq_values(2)=0.0"),
    ("selected_iYq=2", "selected_iYq=3"),
    ("yq_last=3", "yq_last=4"),
])
def test_malformed_serialized_axes_rejected_by_both_readers(tmp_path, native_internal_io, old, new):
    eos = _make_eos_with_m10_axes()
    eos.write_internal_directory(tmp_path / "source")
    path = tmp_path / "source/eos_data.nml"
    text = path.read_text()
    assert old in text
    path.write_text(text.replace(old, new))
    with pytest.raises(ValueError, match="axis"):
        EOSData.from_internal_directory(tmp_path / "source")
    result = _native_roundtrip(native_internal_io, tmp_path / "source", tmp_path / "native")
    assert result.returncode != 0
    assert "axis" in result.stdout.lower()


@pytest.mark.parametrize("fault", ["missing", "duplicate", "density", "partial_axis"])
def test_invalid_full_tensor_claim_rejected_by_both_readers(tmp_path, native_internal_io, fault):
    eos = _make_eos_with_m10_axes()
    eos.q_full = np.ones((1, 3, 7, eos.n))
    eos.write_internal_directory(tmp_path / "source")
    path = tmp_path / "source/eos_data.csv"
    with path.open() as stream:
        reader = csv.DictReader(stream)
        fields, rows = reader.fieldnames, list(reader)
    if fault == "missing":
        rows.pop()
    elif fault == "duplicate":
        rows[eos.n]["iy_local"] = "1"
    elif fault == "density":
        rows[eos.n]["nb"] = "8.0"
    else:
        nml = tmp_path / "source/eos_data.nml"
        nml.write_text(nml.read_text().replace("naxis_t=1", "naxis_t=2"))
    with path.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    with pytest.raises(ValueError):
        EOSData.from_internal_directory(tmp_path / "source")
    result = _native_roundtrip(native_internal_io, tmp_path / "source", tmp_path / "native")
    assert result.returncode != 0


def test_partial_multi_axis_nadd2_rejects_unrepresented_cells(tmp_path):
    eos = _make_eos_with_m10_axes()
    eos.q_extra_count = eos.nadd_max = 2
    with pytest.raises(ValueError, match="partial"):
        eos.write_internal_directory(tmp_path)


def test_legacy_cold_singleton_extra_view_is_preserved(tmp_path, native_internal_io):
    eos = _make_eos_with_m10_axes()
    eos.nYq = 1
    eos.yq_axis = np.array([.05])
    eos.yq_first = eos.yq_last = 2
    eos.q_extra_count = eos.nadd_max = 1
    eos.q_extra = np.linspace(.1, .2, eos.n)
    eos.write_internal_directory(tmp_path / "source")
    result = _native_roundtrip(native_internal_io, tmp_path / "source", tmp_path / "native")
    assert result.returncode == 0, result.stdout + result.stderr
    back = EOSData.from_internal_directory(tmp_path / "native")
    assert back.q_full.size == 0
    assert back.q_extra_full.shape == (1, 1, 1, eos.n)
    np.testing.assert_array_equal(back.q_extra_full[0, 0, 0], eos.q_extra)


def test_noncanonical_duplicate_axis_index_rejected(tmp_path, native_internal_io):
    eos = _make_eos_with_m10_axes()
    eos.write_internal_directory(tmp_path / "source")
    path = tmp_path / "source/eos_data.nml"
    entry = " yq_values(2)=5.00000000000000028e-02"
    path.write_text(path.read_text().replace(entry, entry + "\n" + entry.replace("(2)", "(02)")))
    with pytest.raises(ValueError, match="axis"):
        EOSData.from_internal_directory(tmp_path / "source")
    result = _native_roundtrip(native_internal_io, tmp_path / "source", tmp_path / "native")
    assert result.returncode != 0
    assert "axis" in result.stdout.lower()
