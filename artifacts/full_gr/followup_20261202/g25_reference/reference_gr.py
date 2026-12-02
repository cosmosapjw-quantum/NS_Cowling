"""Local outgoing full-GR axial comparison on the source-reconstructed A+DH crust."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import root_scalar

from compose_modes.elastic import fluid_to_solid, sa_rhs
from compose_modes.exterior import ExteriorProblem
from reference_probe import C, KM, MSUN_KM, PI, REF, IDENTITIES, read_sources, tov


def shell_grid(intervals, shift, radius, cuts):
    # Build transfer in the direction of increasing log(p), from traction-free surface to core.
    blocks = []
    for hi, lo, bg, density, mu_hi, mu_lo in reversed(intervals):
        l = np.linspace(lo,hi,2*cuts+1)
        r, m, phi = bg(l)
        x = r/radius
        F = np.exp(phi+shift)*np.sqrt(1-2*m/r)
        A = np.exp(2*(phi+shift))
        e, p = density(l), np.exp(l)
        H = (e+p)*radius**2
        mu = np.exp(mu_lo+(l-lo)/(hi-lo)*(mu_hi-mu_lo))*radius**2
        jac = -r*(r-2*m)*p/((e+p)*(m+4*PI*r**3*p))/radius
        # Vectorized linear SA Eqs.49–52, Taylor polynomial in w^2.
        B = np.zeros((len(l),4,4))
        D = np.zeros_like(B)
        B[:,0,1] = -x*x
        B[:,0,2] = -16*PI*x*x*A*mu
        B[:,1,0] = -4*A/x**4
        B[:,1,3] = -16*PI*A/x**4
        D[:,1,0] = 1/x**2
        B[:,2,0] = -1/x**2
        B[:,2,3] = 1/(mu*x**4)
        B[:,3,1] = -x**4*H
        B[:,3,2] = 4*A*mu*x*x
        D[:,3,2] = -x**4*H
        # Check independently against the repository's scalar operator before changing coordinates.
        test = np.array([.3,-.2,.77,-.013])
        ix = cuts
        w = .3-.09j
        reference = sa_rhs(2,x[ix],w,F[ix],A[ix],H[ix],mu[ix],test)
        np.testing.assert_allclose((B[ix]+w*w*D[ix])@test/F[ix], reference, rtol=1e-12)
        step = (hi-lo)/cuts
        B *= (step*jac/F)[:,None,None]
        D *= (step*jac/F)[:,None,None]
        for j in range(0,len(l)-1,2):
            blocks.append((B[j:j+3],D[j:j+3]))
    return tuple(np.stack(col) for col in zip(*blocks))


class Matcher:
    def __init__(self, model, crust, mu, core, cuts, exterior):
        samples = []
        physical, intervals, self.shift, _, self.tail = tov(crust,mu,core,REF[model][0],samples)
        mass, self.R, _, rcore = physical
        self.mass = mass*MSUN_KM
        self.xb = rcore/self.R
        self.xt = float(intervals[-1][2](intervals[-1][1])[0])/self.R
        self.ext = ExteriorProblem(self.mass, 2, "axial")
        self.method = exterior
        self.B, self.D = shell_grid(intervals,self.shift,self.R,cuts)
        r,m,phi,e,p = np.array(samples).T
        F = np.exp(phi+self.shift)*np.sqrt(1-2*m/r)
        A = np.exp(2*(phi+self.shift))
        self.geom = PchipInterpolator(r/self.R,np.column_stack([F,A]),axis=0)
        grid = np.geomspace(1.e-3,self.xb,128*cuts+1)
        mid = (grid[1:]+grid[:-1])/2
        x = np.column_stack([grid[:-1],mid,grid[1:]])
        F, A = np.moveaxis(self.geom(x),-1,0)
        step = np.diff(grid)[:,None]/F
        self.core_B = np.zeros((*x.shape,2,2))
        self.core_D = np.zeros_like(self.core_B)
        self.core_B[:,:,0,1] = -x*x*step
        self.core_B[:,:,1,0] = -4*A/x**4*step
        self.core_D[:,:,1,0] = step/x**2
        self.surf_F = np.sqrt(1-2*self.mass/self.R)*np.exp(self.shift+intervals[-1][2](intervals[-1][1])[2])
        self.calls = 0

    def core_line(self,w):
        # Fluid part of the same SA chart. Regular RW Master Z~r^3 gives a~x^4, b~-4F x.
        x0 = 1.e-3
        y = np.array([x0**4,-4*self.geom(x0)[0]*x0],complex)
        ops = self.core_B+w*w*self.core_D
        a,b,c = ops[:,0],ops[:,1],ops[:,2]
        eye = np.eye(2)
        k1 = a
        k2 = b@(eye+.5*k1)
        k3 = b@(eye+.5*k2)
        k4 = c@(eye+k3)
        z = y
        for step in eye+(k1+2*k2+2*k3+k4)/6:
            z = step @ z
        return z/z[0]

    def mismatch(self, w, solid):
        self.calls += 1
        omega = w*C/(KM*self.R)
        if self.method == "collocation":
            ext = self.ext.collocation(omega,self.R,theta=1.15,points=144)
        else:
            ext = self.ext.contour(omega,self.R,theta=1.15,rtol=3e-10,order=14)
        z, p = ext["state"]
        # Vacuum radial matching through the sub-millimetre iron completion.
        # The tiny shell uses the endpoint vacuum line; tail thickness is reported separately.
        line = fluid_to_solid(self.xt,self.surf_F,[z,p*self.R/self.mass])
        line /= line[0]
        num = 4 if solid else 2
        matrices = self.B[:,:,:num,:num]+w*w*self.D[:,:,:num,:num]
        a,b,c = matrices[:,0],matrices[:,1],matrices[:,2]
        eye = np.eye(num)
        k1 = a
        k2 = b@(eye+.5*k1)
        k3 = b@(eye+.5*k2)
        k4 = c@(eye+k3)
        transfer = eye + (k1+2*k2+2*k3+k4)/6
        state = np.eye(num,dtype=complex)[:,[0,2] if solid else [0]]
        state[1,0] = line[1]
        for op in transfer:
            state = op @ state
        incoming = self.core_line(w)
        metric = state[1]-incoming[1]*state[0]
        if not solid:
            return metric[0]
        traction = state[3]
        return metric[0]*traction[1] - metric[1]*traction[0]

    def locate(self, hz, tau, solid):
        start = (2*PI*hz - (1j/tau if tau else 0))*self.R*KM/C
        base = self.calls
        # Complex secant using only the frozen tabulated rows for the orbit, no parameter fitting.
        z = root_scalar(lambda w: self.mismatch(w,solid), x0=start*(1+.0004),
                        x1=start*(1-.0006),method="secant",xtol=2e-13,maxiter=20)
        if not z.converged or abs(z.root/start-1)>.025:
            raise RuntimeError(f"local locator failed {hz} Hz")
        w = z.root
        probe = self.mismatch(w+start*1e-4,solid)
        residual = abs(self.mismatch(w,solid)/probe)
        if not np.isfinite(residual) or residual>3e-6:
            raise RuntimeError(f"scaled root mismatch {residual}")
        omega = w*C/(KM*self.R)
        return dict(real_Hz=omega.real/(2*PI), reference_Hz=hz, relative_Hz=omega.real/(2*PI*hz)-1,
                    damping_s=-1/omega.imag if tau else None, reference_tau_s=tau,
                    relative_tau=-1/(omega.imag*tau)-1 if tau else None,
                    seed_offset_scaled_residual=residual, frequency_calls=self.calls-base)


def main():
    p = argparse.ArgumentParser()
    for name in IDENTITIES:
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args = p.parse_args()
    crust, mu, core, _ = read_sources(args)
    rows = []
    for model, torsion in (("A1b",[31.097,881.15,1449.2]),("A2b",[27.169,1794.2,2962.9])):
        for cuts, ext in ((3,"collocation"),(6,"collocation"),(12,"collocation"),(12,"contour")):
            matcher = Matcher(model,crust,mu,core,cuts,ext)
            cases = [(f"t{i}", hz, None, True) for i,hz in enumerate(torsion)]
            if model=="A2b":
                cases.extend([("w_fluid",9119.13825,71.5778249e-6,False),
                              ("w_solid",9119.13834,71.5778266e-6,True)])
            for name,hz,tau,solid in cases:
                row = dict(model=model,subdivisions=cuts,exterior=ext,branch=name)
                try:
                    row.update(matcher.locate(hz,tau,solid))
                except (ValueError,RuntimeError,FloatingPointError) as ex:
                    row["unresolved"] = str(ex)
                rows.append(row)
                print(row,flush=True)
                args.output.write_text(json.dumps(dict(rows=rows),indent=2,allow_nan=False)+"\n")

    if len(rows) != 32 or any("unresolved" in row for row in rows):
        raise SystemExit("At least one prescribed local root remains unresolved; inspect the output.")


if __name__ == "__main__":
    main()
