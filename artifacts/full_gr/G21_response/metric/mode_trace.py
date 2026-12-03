"""Apply the mixed exterior curvature row to the leading normalized G21 metric."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import eval_jacobi, gammaln, hyp2f1, lpmv, roots_legendre

from curvature import ROOT, M, SPIN

sys.path.insert(0,str(ROOT/"artifacts/full_gr/G23_next/tensor"))
sys.path.insert(0,str(ROOT/"artifacts/full_gr/G21_cubic/relativistic"))
from tensor_action import geometry, jets
from exterior_response import root
from compose_modes.background import solve_background
from compose_modes.rotating_modes import Pencil, RestMassPolytrope
from compose_modes.slow_rotation import SlowRotationBackground


def metric(C,x,th):
    f = 1-2*C/x
    return np.diag([-f,1/f,x*x,(x*np.sin(th))**2])


def axial_metric(C,ell,x,th,radial=None):
    # LFA Eq. (13) at phi=0, Schwarzschild near-zone vacuum exterior.
    mu = np.cos(th)
    sn = np.sin(th)
    norm = np.sqrt((2*ell+1)/(4*np.pi)*np.exp(gammaln(ell-M+1)-gammaln(ell+M+1)))
    y = norm*lpmv(M,ell,mu)
    prev = norm*lpmv(M,ell-1,mu) if ell>M else 0.
    dth = (ell*mu*y-(ell+M)*prev)/sn
    a,b,c = ell-1,ell+2,2*ell+2
    h = x**(-ell)*hyp2f1(a,b,c,2*C/x)/hyp2f1(a,b,c,2*C) if radial is None else radial(x)
    arr = np.zeros((4,4),complex)
    arr[0,2] = arr[2,0] = h*M*y/sn
    arr[0,3] = arr[3,0] = 1j*h*sn*dth
    return arr


def spin_y(ell, mu):
    alpha, beta = abs(M+SPIN),abs(M-SPIN)
    def unnormalized(u):
        return (1-u)**(alpha/2)*(1+u)**(beta/2)*eval_jacobi(ell-M,alpha,beta,u)
    nodes, weights = roots_legendre(36)
    return unnormalized(mu)/np.sqrt(2*np.pi*(weights@unnormalized(nodes)**2))


def extract(C,ell,x,mu,step,amplitude,radial=None):
    th = np.arccos(mu)
    gjet = jets(lambda r,t:metric(C,r,t),x,th,step)
    hjet = jets(lambda r,t:axial_metric(C,ell,r,t,radial),x,th,step,m=M)
    n = np.array([1,-(1-2*C/x),0,0])/2
    mb = np.array([0,0,1,-1j/np.sin(th)])/(np.sqrt(2)*x)
    def scalar(sign):
        data = tuple(g+sign*amplitude*h for g,h in zip(gjet,hjet))
        riemann = geometry(data)[3]
        return -np.einsum("i,j,k,l,ijkl",n,mb,n,mb,riemann)
    return (scalar(1)-scalar(-1))/(2*amplitude)


def response(C,ell):
    mu = np.linspace(-.83,.85,9)
    angular = spin_y(ell,mu)
    cases = []
    for step,amp in ((.002,1e-5),(.001,5e-6)):
        samples = []
        for x in (1.,1.05):
            curvature = np.array([extract(C,ell,x,z,step,amp) for z in mu])
            projected = angular@curvature/(angular@angular)
            mismatch = np.linalg.norm(curvature-projected*angular)/np.linalg.norm(curvature)
            samples.append((projected,mismatch))
        x = 1.05
        p = -ell-SPIN-1
        a,b,c = -p,-p-SPIN,2*ell+2
        expected = x**(p-4)*hyp2f1(a,b,c,2*C/x)/hyp2f1(a,b,c,2*C)
        radial_error = abs(samples[1][0]/(samples[0][0]*expected)-1)
        cases.append(dict(step=step,amp=amp,psi0=float(samples[0][0].real),
                          imag=float(samples[0][0].imag),
                          angular_relative=max(s[1] for s in samples),radial_relative=radial_error))
    if abs(cases[-1]["imag"])>1e-6 or max(cases[-1]["angular_relative"],cases[-1]["radial_relative"])>1e-5:
        raise ValueError(("static metric to curvature",C,ell,cases))
    return cases


def mode_rows(bg,ds,transfer,centers,L,degree):
    x = (1-np.cos(np.pi*(np.arange(3*degree)+.5)/(3*degree)))/2
    coeff = SlowRotationBackground.solve(bg,rtol=3e-11,step=.02)
    p = Pencil(coeff,M,L,degree,x)
    # Rows extending by one harmonic retain the edge 14 -> 15 coupling.
    ell = np.array(ds["ell"])
    matrix = np.diag(ds["D_aw"])+np.diag(ds["psi4_aw_output_ell_plus1_input_ell"],-1)
    matrix += np.diag(ds["psi4_aw_output_ell_input_ell_plus1"],1)
    rows = []
    for center in centers:
        k = root(p,center)
        residual,v,_ = p.fit(k)
        profile = p.profile(v,np.array([1.]))
        h = np.array([float(profile["h",int(l)][0]) if l in p.ax else 0 for l in ell])
        psi = h*transfer
        rate = ds["I_geom_over_R3"]*(M-k)
        force = rate*(matrix@psi)
        rows.append(dict(kappa=k,surface_U2=float(profile["U",M][0]),
                         normalized_residual=residual,metric_h=h.tolist(),psi4=psi.tolist(),
                         mixed_rhs_per_eta=force.tolist(),
                         mixed_rhs_l2_norm_ratio=np.linalg.norm(force)/np.linalg.norm(psi)))
    return dict(L=L,n=degree,branches=rows)


def main(output):
    stored = json.loads(Path(__file__).with_name("results.json").read_text())
    seq = json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    cfg = json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())
    rows = []
    for data,original in zip(stored["models"],seq["models"]):
        C = data["compactness"]
        checks = {l:response(C,l) for l in range(2,15,2)}
        transfer = np.array([checks[l][-1]["psi0"] if l in checks else 0 for l in data["ell"]])
        bg = solve_background(RestMassPolytrope(cfg["model"]["K_km2"]),
                              central_h=original["background"]["h"],rtol=2e-11,max_step_h=.003)
        centers = [v["kappa0"] for v in data["branches"]]
        groups = [mode_rows(bg,data,transfer,centers,L,n) for L,n in ((10,12),(14,16))]
        rows.append(dict(compactness=C,ell=data["ell"],unit_metric_transfer=checks,groups=groups))
    output.write_text(json.dumps(dict(scope="R0^2 delta-Psi4 and the mixed term on its exterior derivative RHS; U2(1)=1",
                                      models=rows),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    main(parser.parse_args().output)
