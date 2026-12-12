"""Reproduce the normalized-table differential and native comparison.

Run with Python, NumPy, SciPy and gfortran. By default no git history is
needed. --compare-baseline also checks out two historical source blobs in
a temporary directory and executes them with the same test harness.
"""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import time

import numpy as np
import scipy
from scipy.interpolate import PchipInterpolator


ROOT = Path(__file__).resolve().parents[1]
BASELINE = "ae1378fc096cdcdb7ef2f8d3b4b25383b4758bf5"
PY = Path("python_frontend/compose_cowling/direct_barotrope.py")
EOS = Path("oscillation_source/solutions/src/eos")
F90 = EOS / "ns_table_eos.f90"
SUPPORT = Path("oscillation_source/support/src")
DEPS = [SUPPORT / f"ns_{name}.f90" for name in ("precision", "status", "table_io")]
DEPS.append(EOS / "ns_eos_types.f90")
FLAGS = ["-std=f2018", "-O2", "-fcheck=all", "-ffpe-trap=invalid,zero,overflow",
         "-ffree-line-length-none"]
MEV_J = 1.602176634e-13
MEV_FM3_PA = 1.602176634e32
X, W = np.polynomial.legendre.leggauss(48)
PROBE = """
program check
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
  real(wp) :: dn,mu,pp,t0,t1,elapsed
  character(len=1024):: path
  integer :: i,k,ios,io
  call get_command_argument(1,path)
  open(newunit=io,file=trim(path),form="unformatted",access="stream",status="replace")
  elapsed=0._wp
  do
    read(*,'(a)',iostat=ios)path
    if(ios/=0)exit
    call load_normalized_table(trim(path),raw,st)
    if(.not.is_ok(st))error stop "read"
    call cpu_time(t0)
    call init_table_eos(raw,model,audit,st)
    if(.not.is_ok(st))then
      print *,trim(path),trim(st%detail)
      error stop "admission"
    end if
    do i=1,raw%n-1
      pp=sqrt(raw%pressure_pa(i)*raw%pressure_pa(i+1))
      call eos_table_at_pressure(model,pp,SIDE_REGULAR,q,st)
      if(.not.is_ok(st))error stop "midpoint"
      write(io) q%pressure_pa,q%energy_j_m3,q%n_b_m3,q%mu_j,q%chi
    end do
    do k=1,3
      i=1+(k-1)*(raw%n-1)/2
      mu=model%mu_knots(i)
      call eos_table_at_mu(model,mu,SIDE_REGULAR,q,dn,st)
      if(.not.is_ok(st))error stop "knot inversion"
      write(io) q%pressure_pa
    end do
    write(io) model%mu_knots
    call cpu_time(t1)
    elapsed=elapsed+t1-t0
  end do
  close(io)
  print *,elapsed
end program
"""


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_provider(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module.DirectBarotrope


def integrate_density(g, left, width):
    # Independent differential on the same PCHIP. No production integrator
    # or Euler identity is used to obtain the reference number density.
    u = left[:, None] + .5*width[:, None]*(1 + X)
    p = np.exp(u)
    return .5*width*(((p + g(u, 1))/(2*p + g(u))) @ W)


def compare(path, provider, stream, results):
    def record(key, values):
        a = np.abs(values)
        if not np.all(np.isfinite(a)):
            raise ArithmeticError(f"{path.name} contains a nonfinite {key}")
        i = int(np.argmax(a))
        value = float(np.asarray(a).flat[i])
        if key not in results or results[key]["maximum"] < value:
            results[key] = {"maximum": value, "file": path.name, "argmax": i}

    n, p, p_si, e, mu = np.loadtxt(path, delimiter=",", skiprows=1,
                                   usecols=(4, 6, 7, 8, 10), unpack=True)
    size = len(n)
    idx = [0, (size-1)//2, size-1]
    u = np.log(p)
    g = PchipInterpolator(u, e-p)
    increments = integrate_density(g, u[:-1], np.diff(u))
    partial = integrate_density(g, u[:-1], .5*np.diff(u))
    ref_n = n[0]*np.exp(np.r_[0, np.cumsum(increments, dtype=np.longdouble)])

    start = time.perf_counter()
    model = provider(p, e, n, mu)
    inv = np.array([model.evaluate_mu(float(model.mu_knots[k])).pressure for k in idx])
    mid = model.evaluate(np.sqrt(p[size//2]*p[size//2+1]))
    results["python_wall_seconds"] += time.perf_counter()-start
    record("py_density_vs_reference", model.number_density_knots/ref_n-1)
    record("py_cell_absolute_log_increment_error", np.diff(model.logn_knots)-increments)
    record("py_density_vs_source", model.number_density_knots/n-1)
    record("py_knot_inverse_pressure", inv/p[idx]-1)

    rows = np.fromfile(stream, dtype=np.float64, count=(size-1)*5).reshape(size-1, 5)
    native_inv = np.fromfile(stream, dtype=np.float64, count=3)
    native_mu = np.fromfile(stream, dtype=np.float64, count=size)
    record("native_knot_inverse_pressure", native_inv/p_si[idx]-1)
    record("native_mu_vs_reference", native_mu/MEV_J/((e+p)/ref_n)-1)
    midp = rows[:, 0]/MEV_FM3_PA
    record("native_midpoint_n_vs_reference", rows[:, 2]/1.e45/(ref_n[:-1]*np.exp(partial))-1)
    record("native_midpoint_energy_vs_reference", rows[:, 1]/MEV_FM3_PA/(midp+g(np.log(midp)))-1)
    record("native_midpoint_chi_vs_reference", rows[:, 4]/(midp/(midp+g(np.log(midp), 1)))-1)
    record("native_vs_py_mu", native_mu/MEV_J/model.mu_knots-1)
    record("native_vs_py_chi_sample", rows[size//2, 4]/mid.sound_speed_sq-1)
    return size-1


def run(work, tables, baseline):
    def source(path):
        if not baseline:
            return ROOT / path
        local = work / path.name
        local.write_bytes(subprocess.check_output(["git", "show", f"{BASELINE}:{path}"], cwd=ROOT))
        return local

    py, native = source(PY), source(F90)
    provider = load_provider(py, "benchmark_direct_" + work.name)
    probe = work / "probe.f90"
    probe.write_text(PROBE, encoding="utf-8")
    exe, data = work / "run", work / "data.bin"
    subprocess.run(["gfortran", *FLAGS, *(ROOT / p for p in DEPS),
                    native, probe, "-o", exe], cwd=work, check=True)
    cp = subprocess.run([exe, data], cwd=work, text=True, check=True, stdout=subprocess.PIPE,
                        input="".join(str(p)+"\n" for p in tables))
    results = {"sha256": {str(PY): sha(py), str(F90): sha(native)},
               "native_stream_sha256": sha(data), "native_cpu_seconds": float(cp.stdout),
               "python_wall_seconds": 0.}
    with data.open("rb") as stream:
        results["cells"] = sum(compare(f, provider, stream, results) for f in tables)
        if stream.read(1) or results["cells"] != 109776:
            raise ValueError("unexpected normalized table or stream size")
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare-baseline", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    tables = sorted((ROOT / "data/eos_original_normalized").glob("*.csv"))
    if len(tables) != 234:
        raise ValueError("expected the complete 234-table cohort")
    inventory = "".join(f"{p.name} {sha(p)}\n" for p in tables)
    report = {
        "schema": "direct-integral-benchmark-v1",
        "command": "python scripts/benchmark_direct_integral.py" + (
            " --compare-baseline" if args.compare_baseline else ""),
        "tables": len(tables),
        "table_inventory_sha256": hashlib.sha256(inventory.encode()).hexdigest(),
        "harness_sha256": sha(Path(__file__)),
        "support_sha256": {str(p): sha(ROOT / p) for p in DEPS},
        "platform": platform.platform(), "python": platform.python_version(),
        "numpy": np.__version__, "scipy": scipy.__version__,
        "compiler": subprocess.check_output(["gfortran", "--version"], text=True).splitlines()[0],
        "flags": FLAGS,
        "reference": "GL48 dln(n)/du on the same g(u) PCHIP. SI comparison includes conversion and knot rounding.",
        "metrics": "Max absolute relative differences except absolute log increment. Zero-based index in each comparison. Inverses sample first, lower middle and last knots. Chi sample uses one central cell per table.",
        "timing": "One run. Native CPU includes init, every midpoint, three inverse queries and stream writes, excluding CSV parsing. Python wall includes init, three inverse queries and one midpoint per table.",
    }
    for label in (["baseline", "updated"] if args.compare_baseline else ["updated"]):
        if label == "baseline":
            report["baseline_commit"] = BASELINE
        with tempfile.TemporaryDirectory() as temp:
            report[label] = run(Path(temp), tables, label == "baseline")
    text = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(text, encoding="utf-8")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
