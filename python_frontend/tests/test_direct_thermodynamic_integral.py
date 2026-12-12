"""Independent first-law and inverse checks for both direct table providers."""
from pathlib import Path
import subprocess

import numpy as np
import pytest
from scipy.integrate import quad

from compose_cowling.direct_barotrope import DirectBarotrope


ROOT = Path(__file__).resolve().parents[2]


def wide_cell(pmin):
    # Two knots make the cubic exactly linear in u=log(P). Integrate the
    # density differential independently, including the derivative of g.
    length = -np.log(pmin)
    def density(p):
        def derivative(u):
            return (np.exp(u) + 1/length) / (2*np.exp(u) + 2 + u/length)
        return (1+2*pmin)/940 * np.exp(quad(
            derivative, -length, np.log(p), epsabs=2e-14, epsrel=2e-14)[0])
    p = np.array([pmin, 1.])
    e = p + np.array([1., 2.])
    n = np.array([density(x) for x in p])
    return (p, e, n, (p+e)/n), density


@pytest.mark.parametrize("anchor", ["first", "last"])
@pytest.mark.parametrize("pmin", [1e-12, 1e-30])
def test_first_law_integral_on_wide_and_partial_cells(anchor, pmin):
    columns, density = wide_cell(pmin)
    model = DirectBarotrope(*columns, anchor=anchor)
    for p in (pmin, np.sqrt(pmin), .002, .13, 1.):
        state = model.evaluate(p)
        assert state.number_density == pytest.approx(density(p), rel=4e-13, abs=0.)
        assert state.sound_speed_sq == pytest.approx(p/(p-1/np.log(pmin)), rel=4e-13)
    for i in (0, 1):
        state = model.evaluate_mu(model.mu_knots[i])
        assert state.pressure == columns[0][i]
        assert state.energy == columns[1][i]
    i = 0 if anchor == "first" else 1
    assert model.evaluate(columns[0][i]).number_density == columns[2][i]
    mu = model.evaluate(.13).chemical_potential
    assert model.evaluate_mu(mu).pressure == pytest.approx(.13, rel=4e-13, abs=0.)
    for outside in (np.nextafter(model.mu_knots[0], 0.),
                    np.nextafter(model.mu_knots[-1], np.inf), np.nan):
        with pytest.raises(ValueError, match="outside"):
            model.evaluate_mu(outside)


def test_interior_knots_source_drift_and_differential_error_are_distinct():
    p = np.array([1., 2., 3., 5.])
    e = np.array([10., 12., 16., 23.])
    n = np.array([.01, .012, .016, .022])
    model = DirectBarotrope(p, e, n, (e+p)/n)
    for i, mu in enumerate(model.mu_knots):
        assert model.evaluate_mu(mu).pressure == p[i]
    audit = model.audit()
    assert audit["source_number_density_max_relative_change"] > 1e-4
    assert audit["max_abs_log_density_integral_residual"] < 5e-13
    assert audit["min_dg_du"] >= 0.


@pytest.mark.parametrize("last", [3.1, 3.2])
def test_limited_terminal_slope_is_zero_even_when_pressure_is_tiny(last, native_probe):
    p = np.array([1e-14, 1e-13, 1e-12])
    e = p + [1., 3., last]
    n = (p+e)/[1., 1.01, 1.02]
    columns = p, e, n, (p+e)/n
    model = DirectBarotrope(*columns)
    assert model.audit()["max_chi_sampled"] == 1.
    assert model.evaluate(p[-1]).sound_speed_sq == 1.
    assert native_probe(columns, p[-1])[-2] == 1.


def test_large_chemical_potential_ratio_remains_invertible(native_probe):
    p = np.array([1., 1e14])
    e = p + [1., 2.]
    n = np.array([1., 1e7])
    columns = p, e, n, (p+e)/n
    model = DirectBarotrope(*columns)
    for probe in (1e11, 1e12, 1e13):
        expected = pytest.approx(probe, rel=4e-13, abs=0.)
        assert model.evaluate_mu(model.evaluate(probe).chemical_potential).pressure == expected
        assert native_probe(columns, probe)[-4] == expected


@pytest.fixture(scope="module")
def native_probe(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("direct-integral")
    support = ROOT / "oscillation_source/support/src"
    eos = ROOT / "oscillation_source/solutions/src/eos"
    probe = tmp / "probe.f90"
    probe.write_text("""
program probe
  use ns_precision
  use ns_status
  use ns_table_io
  use ns_eos_types
  use ns_table_eos
  implicit none
  type(normalized_table_t) :: raw
  type(table_audit_t) :: audit
  type(table_eos_t) :: model
  type(eos_state_t) :: q
  type(status_t) :: st
  real(wp) :: dn,mu,query
  integer :: i
  read(*,*) raw%n,query
  allocate(raw%pressure_pa(raw%n),raw%energy_j_m3(raw%n),raw%n_b_m3(raw%n),raw%mu_j(raw%n))
  read(*,*) raw%pressure_pa,raw%energy_j_m3,raw%n_b_m3,raw%mu_j
  raw%ready=.true.
  call audit_table_eos(raw,audit,st)
  if (.not.is_ok(st).and.audit%fully_admitted) error stop "invalid audit"
  i=merge(1,0,audit%fully_admitted)
  call init_table_eos(raw,model,audit,st)
  if (i/=merge(1,0,is_ok(st))) error stop "audit and init disagree"
  print *,st%code
  if (.not.is_ok(st)) stop
  do i=1,raw%n
    call eos_table_at_mu(model,model%mu_knots(i),SIDE_REGULAR,q,dn,st)
    if (.not.is_ok(st)) error stop "knot inversion"
    print *,q%pressure_pa,q%energy_j_m3,q%n_b_m3
  end do
  call eos_table_at_pressure(model,query,SIDE_REGULAR,q,st)
  if (.not.is_ok(st)) error stop "interior pressure"
  mu=q%mu_j
  call eos_table_at_mu(model,mu,SIDE_REGULAR,q,dn,st)
  if (.not.is_ok(st)) error stop "interior inversion"
  print *,q%pressure_pa,q%n_b_m3,q%chi,dn
  mu=nearest(model%mu_knots(1),-1._wp)
  call eos_table_at_mu(model,mu,SIDE_REGULAR,q,dn,st)
  if (is_ok(st).or.q%valid) error stop "out-of-domain query accepted"
end program
""")
    executable = tmp / "probe"
    subprocess.run(["gfortran", "-std=f2018", "-O2", "-fcheck=all",
                    "-ffpe-trap=invalid,zero,overflow", "-ffree-line-length-none",
                    support / "ns_precision.f90", support / "ns_status.f90",
                    support / "ns_table_io.f90", eos / "ns_eos_types.f90",
                    eos / "ns_table_eos.f90", probe, "-o", executable],
                   check=True, cwd=tmp)
    def run(columns, query=.13):
        wire = f"{len(columns[0])} {query:.17g}\n"
        wire += " ".join(format(v, ".17g") for v in np.concatenate(columns))
        result = subprocess.run([executable], input=wire+"\n", cwd=tmp,
                                check=True, text=True, capture_output=True)
        return np.fromstring(result.stdout, sep=" ")
    return run


def test_native_first_law_and_mu_inverse(native_probe):
    columns, density = wide_cell(1e-30)
    result = native_probe(columns)
    assert result[0] == 0
    assert result[1] == columns[0][0] and result[4] == 1.
    assert result[2] == columns[1][0] and result[5] == columns[1][-1]
    assert result[3] == columns[2][0]
    assert result[6] == pytest.approx(density(1.), rel=4e-13, abs=0.)
    assert result[7] == pytest.approx(.13, rel=4e-13, abs=0.)
    assert result[8] == pytest.approx(density(.13), rel=4e-13, abs=0.)
    chi = .13/(.13-1/np.log(1e-30))
    assert result[9] == pytest.approx(chi, rel=4e-13)
    w = .26 + 2 - np.log(.13)/np.log(1e-30)
    assert result[10] == pytest.approx(density(.13)**2/(chi*w), rel=4e-13, abs=0.)


@pytest.mark.parametrize("p,e,n", [
    ([2., 3.], [1., 2.5], [1., 1.5]),        # g < 0 despite g increasing
    ([1., 2.], [10., 12.], [1., .9]),        # source density decreases
    ([1.e25, np.nextafter(1.e25, np.inf)], [2.e25, 4.e25], [1., 1.1]),
    ([1.e25, 1.e25*(1.+1.e-14)], [2.e25, 4.e25], [1., 1.1]),  # one log ulp
    ([1.e-30, 2.e-30], [1., 2.], [1., 1.5]),  # reconstructed mu rounds flat
])
def test_native_and_python_reject_inconsistent_sources(native_probe, p, e, n):
    p, e, n = (np.array(x) for x in (p,e,n))
    columns = (p, e, n, (e+p)/n)
    with pytest.raises(ValueError):
        DirectBarotrope(*columns)
    assert native_probe(columns)[0] != 0


@pytest.mark.parametrize("e,n", [
    ([2., 1.e308], [1., 2.]),                 # secant slope overflows
    ([2., 2.2], [3.e307, 3.1e307]),            # dn/dmu overflows
])
def test_native_range_errors_are_trap_safe(native_probe, e, n):
    p, e, n = np.array([1., 1.1]), np.array(e), np.array(n)
    assert native_probe((p, e, n, (p+e)/n))[0] != 0
