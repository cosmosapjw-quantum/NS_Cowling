"""Local eigenvalue winding and fluid-limit profile measurements for G25.

Run from repository root with PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1.
k=omega*GM/c^3; all interior equations use w=omega*R/c.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import root

from compose_modes.background import BackgroundEOS, solve_background
from compose_modes.contours import SpectralWindow
from compose_modes.elastic_polar import polar_solid_block
from compose_modes.lowfreq import AllVPolarMatching
from compose_modes.material import MaterialModel

FLUID = .17153392682192117 - 6.928640655211625e-8j
SHELL = .1660357904131774 - 2.0155363891934136e-7j
CENTER = .002
SURFACE = 5.e-5
DISK_RADIUS = .00015
RATIOS = [.003, .001, .0003, .0001, .00003, .00001]


def integrate(grid, matrices, w2, y):
    """Fixed mesh RK4, all frequency dependence explicit and analytic."""
    a0, a1 = matrices
    a = a0 + w2*a1
    states = [y]
    for i, h in enumerate(np.diff(grid)):
        start, mid, end = a[2*i:2*i+3]
        k1 = start @ y
        k2 = mid @ (y + .5*h*k1)
        k3 = mid @ (y + .5*h*k2)
        k4 = end @ (y + h*k3)
        y = y + h*(k1 + 2*k2 + 2*k3 + k4)/6
        states.append(y)
    return np.asarray(states)


class ShellWindow:
    def __init__(self, background, ratio, n):
        self.b = b = background
        self.ratio = s = ratio
        self.match = m = AllVPolarMatching(b, SpectralWindow(FLUID, .01, 2, "polar"),
                center=CENTER, surface=SURFACE, angle=.5)
        self.inner = p = m.inside
        self.qa, self.qb = [b.state_at_radius(x*b.radius_km) for x in (.8,.98)]
        hc, ha, hb = b.central_h, self.qa.h, self.qb.h
        self.grids = [hc-np.geomspace(hc-m.hi, hc-ha, n+1),
                      np.geomspace(ha,hb,n+1), np.geomspace(m.hs,hb,n+1)]
        self.matrices = []
        self.affine_error = 0.
        for j, grid in enumerate(self.grids):
            solid = j==1 and s>0
            eye = np.eye(6 if solid else 4, dtype=complex)
            hs = np.empty(2*n+1)
            hs[::2], hs[1::2] = grid, .5*(grid[1:]+grid[:-1])
            m0, m1 = [], []
            for i,h in enumerate(hs):
                q = b.state_at_enthalpy(float(h))
                def block(w):
                    if solid:
                        f = polar_solid_block(2,w,p.q(q),s,eye)[0]
                    else:
                        f = p.low_scaled(q,w,eye)[0]
                    return -f/(q.r_km*q.dPhi_dr)
                a = block(0.)
                d = block(1.)-a
                if i % max(1,n//8)==0:
                    w = .85+.09j
                    exact = block(w)
                    self.affine_error = max(self.affine_error, float(np.linalg.norm(a+w*w*d-exact)/np.linalg.norm(exact)))
                m0.append(a)
                m1.append(d)
            self.matrices.append((np.asarray(m0), np.asarray(m1)))
        if self.affine_error > 1.e-10:
            raise ValueError("frequency interpolation is inconsistent")

    def frames(self, k, exterior):
        m,p,b,s = self.match,self.inner,self.b,self.ratio
        omega=k*m.scale
        w=p.frequency(omega)
        core = integrate(self.grids[0],self.matrices[0],w*w,
                         p.low_center_basis(omega,m.center*m.R))
        I = core[-1]
        O,raw = m.surface_basis_V(omega)
        ocean = integrate(self.grids[2],self.matrices[2],w*w,O)
        O = ocean[-1]
        master = np.column_stack([p.surface_state_to_master(col,omega) for col in raw.T])
        if exterior=="ray":
            ext=m.ext.contour(omega,b.radius_km,theta=.5,endpoint=200.,order=14,rtol=2.e-10)
        elif exterior=="collocation":
            ext=m.ext.collocation(omega,b.radius_km,theta=.5,points=100,scale=12.)
        else:
            raise ValueError(exterior)
        v = ext["state"].copy()
        v[1] /= b.compactness
        wedge = master[0]*v[1]-master[1]*v[0]
        if s>0:
            E = np.zeros((6,3),complex)
            E[[0,1,3],:2] = I[:3]
            E[2,:2] = p.low_scaled(self.qa,w,I)[1]
            E[4,2] = 1.
            shell = integrate(self.grids[1],self.matrices[1],w*w,E)
            B = np.zeros((6,6),complex)
            B[:4,:3] = shell[-1,:4]
            B[:4,3:] = -np.vstack([O[:2],p.low_scaled(self.qb,w,O)[1],O[2]])
            B[4,:3] = shell[-1,5]
        else:
            shell = integrate(self.grids[1],self.matrices[1],w*w,I)
            B = np.zeros((5,5),complex)
            B[:4,:2], B[:4,2:] = shell[-1], -O
        B[-1,-3:] = wedge
        return B, (core,shell,ocean)

    def disk(self, center, radius, exterior, samples=32):
        d, min_sv = [], []
        for k in center + radius*np.exp(2j*np.pi*np.arange(samples)/samples):
            B,_ = self.frames(k,exterior)
            d.append(np.linalg.det(B))
            min_sv.append(np.linalg.svd(B / np.linalg.norm(B,axis=0),compute_uv=False)[-1])
        def count(z):
            delta=np.angle(np.roll(z,-1)/z)
            return dict(winding=float(delta.sum()/(2*np.pi)), max_step_rad=float(np.max(np.abs(delta))))
        return dict(center=[center.real,center.imag], radius=radius, exterior=exterior, samples=samples,
                    all=count(np.array(d)), half=count(np.array(d[::2])), min_abs_det=float(np.min(np.abs(d))),
                    min_boundary_scaled_sigma=float(min(min_sv)),
                    determinant=[[z.real,z.imag] for z in d])

    def profile(self,k0, exterior):
        def f(z):
            B,_ = self.frames(complex(*z),exterior)
            value = np.linalg.det(B/np.linalg.norm(B,axis=0))
            return [value.real,value.imag]
        r = root(f,[k0.real,k0.imag],tol=2.e-11)
        k = complex(*r.x)
        B,states = self.frames(k,exterior)
        sc = np.linalg.norm(B,axis=0)
        _,sv,vh = np.linalg.svd(B/sc)
        a = vh[-1].conj()/sc
        core,shell,ocean = states
        y = [core@a[:2],shell@a[:-3],ocean@a[-3:]]
        # H1,K,W are continuous across both interfaces; V is allowed to slip.
        common = [y[0][:,[0,1,2]], y[1][:,[0,1,3 if self.ratio else 2]], y[2][:,[0,1,2]]]
        x = [np.array([self.b.state_at_enthalpy(float(h)).r_km/self.b.radius_km for h in grid]) for grid in self.grids]
        xp = np.concatenate([x[0],x[1][1:],x[2][-2::-1]])
        yp = np.vstack([common[0],common[1][1:],common[2][-2::-1]])
        sample = np.linspace(.01,.999,201)
        profile = np.column_stack([np.interp(sample,xp,z) for z in yp.T])
        tratio = float(np.max(np.abs(y[1][:,5]*self.ratio))/np.max(np.abs(profile))) if self.ratio else 0.
        row = dict(ratio=self.ratio, k=[k.real,k.imag], solver_success=bool(r.success), solver_message=str(r.message),
                   scaled_sigma_min=float(sv[-1]), scaled_sigma_next=float(sv[-2]), max_T2_over_max_common=tratio,
                   affine_relative_error=self.affine_error)
        # Keep separate one-sided values at contacts where tangential slip is physical.
        shells_x = x[1]
        shell_v = y[1][:,4 if self.ratio else 3]
        interior_v = np.interp(np.linspace(.8,.98,201),shells_x,shell_v)
        slip = np.array([shell_v[0]-y[0][-1,3],shell_v[-1]-y[2][-1,3]])
        return row, profile, interior_v, slip


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n",type=int,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    b = solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
                         completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
    result = dict(n=args.n,background=b.summary(),numpy=np.__version__,scipy=scipy.__version__,profiles=[],windows=[])
    seeds = [FLUID,SHELL,.1755440188-1.73e-7j,.1728795941-9.19e-8j,.1719884469-7.70e-8j,FLUID,FLUID]
    for s,k0 in zip([0.]+RATIOS,seeds):
        model = ShellWindow(b,s,args.n)
        row,profile,shell_v,slip = model.profile(k0,"ray")
        if s==0:
            reference=profile
            reference_v=shell_v
        diff, overlap = [], []
        for z,u in zip(profile.T,reference.T):
            scale = np.vdot(z,u)/np.vdot(z,z)
            diff.append(float(np.linalg.norm(scale*z-u)/np.linalg.norm(u)))
            overlap.append(float(abs(np.vdot(z,u))/(np.linalg.norm(z)*np.linalg.norm(u))))
        # A single phase and amplitude must align all three components.
        weight = 1/np.linalg.norm(reference,axis=0)
        y = (profile*weight).ravel()
        u = (reference*weight).ravel()
        alpha = np.vdot(y,u)/np.vdot(y,y)
        row["joint_relative_error"] = float(np.linalg.norm(alpha*y-u)/np.linalg.norm(u))
        row["shell_V_relative_error_same_scale"] = float(np.linalg.norm(alpha*shell_v-reference_v)/np.linalg.norm(reference_v))
        row["slip_over_ref_V_rms"] = (np.abs(alpha*slip)*np.sqrt(len(reference_v))/np.linalg.norm(reference_v)).tolist()
        if args.n==768:
            row["aligned_common_profile"] = np.stack(((alpha*profile*weight).real,
                                                       (alpha*profile*weight).imag),axis=-1).tolist()
        row.update(component_order=["H1","K","W"], relative_profile_error=diff, absolute_overlap=overlap)
        result["profiles"].append(row)
        print(s, {key: val for key,val in row.items() if key != "aligned_common_profile"},flush=True)
        if s in (0.,.003,.00001):
            center = {0.:FLUID,.003:SHELL,.00001:FLUID}[s]
            for exterior in ("ray","collocation"):
                result["windows"].append(dict(ratio=s, **model.disk(center,DISK_RADIUS,exterior)))
            # A displaced control disk tests false positive winding.
            if s==.003:
                result["windows"].append(dict(ratio=s, **model.disk(center+4*DISK_RADIUS,DISK_RADIUS,"ray")))
        args.out.write_text(json.dumps(result,allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    main()
