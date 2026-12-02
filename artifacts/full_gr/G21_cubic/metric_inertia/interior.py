"""Even-in-frequency spherical axial Einstein block in a leading hybrid pencil."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eig, lstsq, null_space

from compose_modes.background import solve_background
from compose_modes.rotating_modes import Pencil, RestMassPolytrope, basis, exterior_log_derivative
from compose_modes.slow_rotation import SlowRotationBackground

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(HERE.parent/"relativistic"))
from exterior_response import vacuum


def interior_addition(x, metric, ell, basis_values, z):
    """Add to the static tA residual after eliminating the spherical rA row."""
    h, hp, hpp = basis_values
    L = ell*(ell+1)
    a = x*x*metric["e2nu"]/(L-2)
    den = 1-z*a
    if np.any(den <= 0):
        raise ValueError("Axial elimination is singular in this real-frequency domain")
    q = hp-2*h/x[:,None]
    qp = hpp-2*hp/x[:,None]+2*h/x[:,None]**2
    ap = a*(2/x-2*metric["g"])
    return ((z*a/den)[:,None]*(qp+(2/x-metric["gl"])[:,None]*q)
            +(z*ap/den**2)[:,None]*q)


class MetricFamily:
    def __init__(self, coefficient, ellmax, degree):
        x = (1-np.cos(np.pi*(np.arange(3*degree)+.5)/(3*degree)))/2
        p = Pencil(coefficient, 2, ellmax, degree, x)
        self.p = p
        self.labels = np.array(p.blocks)
        self.free = [f for f in p.fields if f[0] in ("U","W")]
        self.dynamic = np.array([k.startswith(("rtheta","theta_phi")) for k in p.blocks])
        self.surface_slopes = {l:vacuum(l, coefficient.tov.compactness)["Dz"] for l in p.ax}

    def pencil(self, z, interior=True, exterior=True):
        p = self.p
        trans = p.T.copy()
        for j,(field,ell) in enumerate(self.free):
            if field != "U":
                continue
            rows = self.labels == f"metric:{ell}"
            h = p.sl["h",ell]
            u = p.sl["U",ell]
            bulk = p.A[rows,h].copy()
            if interior:
                bulk += interior_addition(p.x,p.samples,ell,p.basis["h",ell],z)/p.scales[rows,None]
            val,deriv,_ = basis(np.array([1.]),p.n,ell,"h")
            slope = exterior_log_derivative(ell,p.coeff.tov.compactness)
            if exterior:
                slope += z*self.surface_slopes[ell]
            null = null_space(deriv-slope*val)
            solution,_,rank,_ = lstsq(bulk@null,-p.A[rows,u],cond=1e-13,lapack_driver="gelsy")
            if rank != p.n-1:
                raise ValueError("Rank loss in axial metric constraint")
            trans[h,j*p.n:(j+1)*p.n] = null@solution
        return p.A[self.dynamic]@trans, p.B[self.dynamic]@trans, trans

    def modes(self,z,centers,**parts):
        # Shifted rectangular pencil, independent of reference minimization.
        A,B,T = self.pencil(z,**parts)
        shift = .50
        scale = np.maximum(np.linalg.norm(A,axis=0),np.linalg.norm(B,axis=0))
        U,s,Vh = np.linalg.svd((A+shift*B)/scale,full_matrices=False)
        keep = s > 5e-13*s[0]
        V = Vh[keep].T
        values,vectors = eig((U[:,keep].T@(B/scale)@V)/s[keep,None])
        with np.errstate(divide="ignore",invalid="ignore"):
            ks=shift-1/values
        out = []
        for center in centers:
            idx=np.where((np.abs(ks.imag)<1e-8)&(np.abs(ks.real-center)<.0012))[0]
            if len(idx)!=1:
                raise ValueError(("ambiguous branch disk",center,ks[idx]))
            i=idx[0]
            v=(V@vectors[:,i].real)/scale
            k=float(ks[i].real)
            profile=T@v
            normal=self.p.norm@profile
            if abs(normal)<1e-9*np.linalg.norm(profile):
                raise ValueError("invalid axial normalization")
            v=v/normal
            out.append(dict(kappa=k, max_dynamic_residual=float(np.max(np.abs((A+k*B)@v)))))
        return out


def check_master(bg):
    """Independent source-free Regge-Wheeler equation checks on matter and near surface."""
    R=bg.radius_km
    values=[]
    for x in (.08,.23,.51,.79,.96):
        s=bg.state_at_radius(x*R)
        phi,lam=s.Phi,s.Lambda
        F=np.exp(phi-lam)
        Fx=F*R*(s.dPhi_dr-s.dLambda_dr)
        S=R*(s.dPhi_dr+s.dLambda_dr)
        for ell in (2,3,6):
            L=ell*(ell+1)
            V=np.exp(2*phi)*(L/x**2 -6*s.m_geom_km/(R*x**3)
                                +4*np.pi*R**2*(s.epsilon-s.pressure))
            for z in (-.006,.013):
                # The nonzero master Cauchy data can be freely set at the sample.
                for Z,Zp in ((.9,-.23),(-.4,.87)):
                    Zpp=(V-z)/F**2*Z-Fx/F*Zp
                    h=F*(Z+x*Zp)
                    hp=Fx*(Z+x*Zp)+F*(2*Zp+x*Zpp)
                    q=(hp-2*h/x)/(1-z*x*x*np.exp(-2*phi)/(L-2))
                    exact=(L-2)*np.exp(phi+lam)*Z/x
                    qp=(L-2)*np.exp(phi+lam)*(Zp/x+(S-1/x)*Z/x)
                    # U=-h imposes zero canonical axial current on the sphere.
                    residual=qp+(2/x-S)*q-(L-2)*np.exp(2*lam)*h/x**2
                    values.append([abs(q-exact)/abs(exact),
                                   abs(residual)/(abs(qp)+abs((2/x-S)*q)+abs((L-2)*np.exp(2*lam)*h/x**2))])
    result=np.max(values,axis=0)
    if max(result)>5e-12:
        raise ValueError(("master identity",result))
    return dict(samples=len(values),relative_q=float(result[0]),relative_tA=float(result[1]))


def main(output):
    config = json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())
    old=json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    result={"definition":"z=(omega_in R/c)^2; eta=(Omega R/c)^2/C; fixed spherical equilibrium",
            "scope":"RW spherical axial metric propagation block, including conservative exterior derivative", "models":[]}
    for model,centers in zip(old["models"],([.59017,.43319],[.57911,.42265])):
        bg=solve_background(RestMassPolytrope(config["model"]["K_km2"]),
            central_h=model["background"]["h"],rtol=2e-11,max_step_h=.003)
        C=bg.compactness
        coeff=SlowRotationBackground.solve(bg,rtol=3e-11,step=.02)
        data=dict(compactness=C,master_crosscheck=check_master(bg),order=["sectoral","secondary"],runs=[])
        for L,n in ((8,10),(10,12),(14,16)):
            family=MetricFamily(coeff,L,n)
            initial=family.modes(0,centers)
            k0=np.array([a["kappa"] for a in initial])
            run=dict(L=L,n=n,base=initial,rows=[])
            for (name,interior,exterior) in (("interior",True,False),("exterior",False,True),("combined",True,True)):
                for step in (.001,.00025):
                    minus,plus=[family.modes(sign*step,k0,interior=interior,exterior=exterior) for sign in (-1,1)]
                    kz=np.array([(p["kappa"]-m["kappa"])/(2*step) for p,m in zip(plus,minus)])
                    b=kz*C*(2-k0)**2
                    run["rows"].append(dict(block=name,z_step=step,minus=minus,plus=plus,b_eta=b.tolist()))
            data["runs"].append(run)
        result["models"].append(data)
        print(C,run["rows"][-1],flush=True)
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    main(parser.parse_args().output)
