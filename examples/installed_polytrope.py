"""Direct installed original API example: analytic EOS -> TOV -> Cowling f mode.

EOS and controls are copied from the upstream native polytrope regression.
This is an analytic numerical control, not a fitted nuclear EOS.
No sys.path manipulation: imports must resolve to the installed distribution.
"""
import json
import numpy as np
import compose_eos
from compose_eos.stellar_background import solve_background
from compose_eos.stellar_cowling import CowlingSettings, solve_mode


class AnalyticGamma2Polytrope:
    mb = 939.0  # baryon rest energy, MeV
    K = 400.0   # MeV fm^3; P=K*n^2 and epsilon=mb*n+P in MeV/fm^3

    def enthalpy_at_density(self, n):
        if not 0 <= n <= 1.2:
            raise ValueError("polytrope density outside [0,1.2] fm^-3")
        return float(np.log1p(2*self.K*n/self.mb))

    def state_at_enthalpy(self, h):
        if not 0 <= h <= self.enthalpy_at_density(1.2):
            raise ValueError("polytrope enthalpy outside source support")
        n = self.mb*np.expm1(h)/(2*self.K)
        p = self.K*n*n
        e = self.mb*n+p
        cs = 2*self.K*n/(self.mb+2*self.K*n)
        return dict(n=float(n), p=float(p), epsilon=float(e), cs2_over_c2=float(cs))


def main():
    eos = AnalyticGamma2Polytrope()
    star = solve_background(eos, 0.4, backend="fortran_dvode", native_samples=8193,
                            surface_h=1e-4, rtol=1e-10, atol=1e-12, max_step_h=0.002)
    mode = solve_mode(star, [1594.59, 1693.7],
                      CowlingSettings(surface_h=1e-4, rtol=1e-9, atol=1e-12),
                      backend="fortran_dvode", native_samples=8193, profile_points=240)
    result = dict(api_file=compose_eos.__file__, central_density_fm3=0.4,
                  mass_msun=star.mass_msun, radius_km=star.radius_km,
                  f_frequency_hz=mode["frequency_hz"], W_nodes=mode["W_nodes"], V_nodes=mode["V_nodes"],
                  surface_enthalpy_cutoff=1e-4,
                  scope="analytic Gamma=2 equilibrium EOS, native TOV and fixed-metric Cowling; no finite-rate/fullGR closure")
    print(json.dumps(result, indent=2))
    return result


if __name__ == "__main__":
    main()
