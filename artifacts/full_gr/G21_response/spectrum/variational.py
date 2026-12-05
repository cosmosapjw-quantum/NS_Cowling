"""Constrained weak circulation problem for the two leading axial-led hybrids.

From repository root: PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1
python3 artifacts/full_gr/G21_response/spectrum/variational.py /tmp/spectrum.json
"""
import argparse
import json
import sys
from pathlib import Path
from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.linalg import block_diag, eigh, solve, svd
from scipy.special import gammaln, hyp2f1, lpmv
from scipy.interpolate import BarycentricInterpolator
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "artifacts/full_gr/G23_development/g21_bridge"))
from third_harmonic import make_background
from compose_modes.rotating_modes import sample_background

background = lru_cache(maxsize=12)(make_background)



def radial_ivp(c, x):
    """Independent dimensionless K=G=c_light=1 TOV + dragging in radius."""
    def integrate(hc):
        r0 = 1e-6
        rho = np.expm1(hc)/2
        p0 = rho**2
        e0 = rho+p0
        q0 = 4*np.pi*(e0+p0)
        init = (hc-2*np.pi*(e0/3+p0)*r0**2, 4*np.pi*e0*r0**3/3,
                1+2*q0*r0**2/5, 4*q0*r0/5)
        def rhs(r,y):
            h,m,w,dw = y
            b = 1-2*m/r
            rho = np.expm1(h)/2
            p = rho*rho
            e = rho+p
            g = (m/r**2+4*np.pi*r*p)/b
            gl = 4*np.pi*r*(e+p)/b
            return (-g,4*np.pi*r**2*e,dw,(gl-4/r)*dw+4*gl*w/r)
        def surface(_,y):
            return y[0]
        surface.terminal = True
        surface.direction = -1
        res = solve_ivp(rhs,(r0,3),init,events=surface,dense_output=True,
                        method="DOP853",rtol=2e-12,atol=1e-14,max_step=.012)
        if not res.success or len(res.t_events[0])!=1:
            raise ValueError("TOV free surface")
        R = res.t_events[0][0]
        hs,M,ws,ds = res.y_events[0][0]
        return M/R,R,ws+R*ds/3,res.sol
    hc = brentq(lambda h:integrate(h)[0]-c,.015,.36,xtol=1e-14)
    C,R,normalizer,solution = integrate(hc)
    r = R*x
    h,m,w,dw = solution(r)
    rho = np.expm1(h)/2
    p = rho**2
    e = rho+p
    b = 1-2*m/r
    g = R*(m/r**2+4*np.pi*r*p)/b
    gl = R*4*np.pi*r*(e+p)/b
    sample = dict(phi=.5*np.log1p(-2*C)-h, la=-.5*np.log(b), H=(p+e)*R*R,
                  g=g,gl=gl,w=w/normalizer,wp=R*dw/normalizer,e2l=1/b)
    return sample,dict(hc=hc,radius_K_units=R,actual_C=C,drag_normalization=normalizer)


def regular(x, l, nr, polar=False):
    # Riesz basis of regular profiles on [0,1], including W(1)=0.
    t = 2*x*x - 1
    P = legvander(t, nr-1)
    dP = np.zeros_like(P)
    for n in range(1, nr):
        dP[:, n] = n*P[:, n-1] + t*dP[:, n-1]
    p = l if polar else l+1
    f, df = x**p, p*x**(p-1)
    if polar:
        f, df = f*(1-x*x), df*(1-x*x)-2*x*f
    return f[:, None]*P, df[:, None]*P + (4*x*f)[:, None]*dP


def transform(F):
    _, s, vh = svd(F, full_matrices=False)
    keep = s > s[0]*2e-13
    return vh[keep].T / s[keep]


def norm_harmonic(l, m, mu):
    norm = np.exp(.5*(np.log((2*l+1)/2)+gammaln(l-m+1)-gammaln(l+m+1)))
    P = lpmv(m,l,mu)
    prev = lpmv(m,l-1,mu) if l>m else 0
    dtheta = (l*mu*P-(l+m)*prev)/np.sqrt(1-mu*mu)
    return P*norm, dtheta*norm


def vacuum(l, C):
    a, b, c = l-1, l+2, 2*l+2
    return -l-2*C*a*b/c*hyp2f1(a+1,b+1,c+1,2*C)/hyp2f1(a,b,c,2*C)


def metric_green(x, dx, bg, l, c, nr, U):
    # -(j h')' + j V h = -16 pi weight U; surface h'=dlog h.
    j = np.exp(-bg["phi"]-bg["la"])
    pot = ((l*(l+1)-2)*bg["e2l"]+2)/x**2 + 2*bg["gl"]/x
    h, dh = regular(x,l,nr+4)
    dlog = vacuum(l,c)
    # exterior j(R)=1, exterior field decays.
    F = np.vstack((np.sqrt(j*dx)[:,None]*dh, np.sqrt(j*dx*pot)[:,None]*h,
                   np.sqrt(-dlog)*np.ones((1,h.shape[1]))))
    S = transform(F)
    h = h @ S
    weight = dx*bg["H"]*np.exp(bg["la"]-bg["phi"])
    source = h.T @ (weight[:,None]*U)
    # In the energy-orthonormal metric basis the static inverse is identity.
    correction = -16*np.pi*l*(l+1)*(source.T @ source)
    return correction


class Problem:
    def __init__(self, c, lmax, nr, radial_order=68, angular_order=42, *, independent_background=False):
        x, dx = leggauss(radial_order)
        x, dx = (x+1)/2, dx/2
        mu, dmu = leggauss(angular_order)
        s = np.sqrt(1-mu*mu)
        if independent_background:
            bg, self.ivp = radial_ivp(c,x)
        else:
            bg = sample_background(background(c,1),x)
        A = dx*bg["H"]*np.exp(bg["la"]-bg["phi"])
        phi, gl = bg["g"], bg["gl"]
        w, wp = bg["w"], bg["wp"]
        enthalpy = .5*np.log(1-2*c)-bg["phi"]
        cs2 = -np.expm1(-enthalpy)
        # derivative of log baryon shell density n e^Lambda
        dlog = (gl-phi)-phi/cs2
        # Use a basis orthonormal in the bare fluid kinetic form. Assemble
        # d(h u_phi)/Omega directly in theta and radial coordinates.
        Lblocks, Fblocks, massblocks, fields = [], [], [], []
        self.profiles = {}
        self.slices = {}
        self.x = x
        self.weight = A
        self.B = bg["e2l"]
        self.lmax = lmax
        start = 0
        for l in range(2,lmax+1):
            polar = l % 2 == 1
            lam = l*(l+1)
            Y, Yt = norm_harmonic(l,2,mu)
            u, du = regular(x,l,nr,polar=polar)
            if polar:
                v = ((1+x*dlog)[:,None]*u + x[:,None]*du)/lam
                T = transform(np.vstack((np.sqrt(A*bg["e2l"])[:,None]*u,
                                         np.sqrt(A*lam)[:,None]*v)))
                W, V = u@T, v@T
                d = (x*(wp-2*phi*w)+2*w)
                # L here is xi . grad[(h u_phi)/Omega] / (h u^t).
                ell = (d[:,None]*W)[:,None,:]*(s*s*Y)[None,:,None]
                ell += (2*w[:,None]*V)[:,None,:]*(s*mu*Yt)[None,:,None]
                az = V[:,None,:]*(2*Y/s**2)[None,:,None]
                correction = W.T @ ((-4*A*x*gl/lam)[:,None]*W)
                self.profiles["W",l] = W
                self.profiles["V",l] = V
            else:
                T = transform(np.sqrt(lam*A)[:,None]*u)
                U = u@T
                ell = (4*w[:,None]*U)[:,None,:]*(mu*Y)[None,:,None]
                az = U[:,None,:]*(Yt/s)[None,:,None]
                correction = metric_green(x,dx,bg,l,c,nr,U)
                self.profiles["U",l] = U
            scale = np.sqrt(A[:,None]*dmu[None,:])[:,:,None]
            Lblocks.append((scale*ell).reshape(-1,len(T.T)))
            Fblocks.append((scale*az).reshape(-1,len(T.T)))
            massblocks.append(correction)
            self.slices[l] = slice(start,start+len(T.T))
            fields.append((l,len(T.T)))
            start += len(T.T)
        cross = np.column_stack(Lblocks).T @ np.column_stack(Fblocks)
        self.K = cross+cross.T
        self.correction = block_diag(*massblocks)
        self.I = np.eye(start)
        self.fields = fields
        self.c = c

    def shapes(self, vectors):
        out = []
        for (kind,l), values in self.profiles.items():
            factor = self.B if kind=="W" else l*(l+1)
            part = values @ vectors[self.slices[l]]
            out.append(np.sqrt(factor*self.weight)[:,None]*part)
        return np.vstack(out)

    def solve(self, metric_fraction=1):
        M = self.I + metric_fraction*self.correction
        vals, vecs = eigh(self.K,M)
        return vals, vecs, M


def select(problem, last, seed, span=.035, metric_fraction=1):
    vals, vectors, M = problem.solve(metric_fraction)
    ix = np.flatnonzero(abs(vals-seed)<span)
    if len(ix)==0:
        raise ValueError(f"empty window at C={problem.c}, k={seed}")
    shapes = problem.shapes(vectors[:,ix])
    shapes /= np.linalg.norm(shapes,axis=0)
    if last is None:
        i = np.argmin(abs(vals[ix]-seed))
        overlap = None
    else:
        end = min(len(last),len(shapes))
        overlap = abs(last[:end] @ shapes[:end])
        i = np.argmax(overlap)
        overlap = float(overlap[i])
    k, v = vals[ix[i]], vectors[:,ix[i]]
    residual = np.linalg.norm(problem.K@v-k*M@v)/np.linalg.norm(M@v)
    return dict(kappa=float(k), previous_fluid_overlap=overlap,
                algebraic_residual=float(residual), candidates=int(len(ix)),
                rayleigh=float(v@problem.K@v/(v@M@v)),
                metric_fraction=metric_fraction), shapes[:,i]


def study():
    # The first branch is anchored to the tabulated Newtonian axial-led
    # secondary, the second to exact 2/(m+1); finite-C frequencies held out.
    cgrid = [.001,.03,.06,.09,.12,.15,.165]
    seed = [.5173,2/3]
    prev = [None,None]
    sequence = []
    anchors = {}
    for c in cgrid:
        p = Problem(c,10,8)
        rows = []
        for i in range(2):
            if i == 1 and prev[i] is None:
                # The Newtonian sectoral r mode is purely toroidal with U2~x^3.
                # At C=.001 a neighboring value is closer to 2/3 in frequency.
                template = np.zeros(len(p.profiles)*len(p.x))
                template[:len(p.x)] = np.sqrt(6*p.weight)*p.x**3
                prev[i] = template/np.linalg.norm(template)
            r, prev[i] = select(p,prev[i],seed[i])
            if r["previous_fluid_overlap"] is not None and r["previous_fluid_overlap"] < .98:
                raise ValueError("loss of mode identity along compactness sequence")
            rows.append(r)
            seed[i] = r["kappa"]
        sequence.append(dict(C=c, lmax=10, radial_basis=8, modes=rows))
        if c in (.15,.165):
            anchors[c] = [(row["kappa"], shape.copy()) for row,shape in zip(rows,prev)]
    fine, checks = [], []
    for c, branches in anchors.items():
        for lmax,nr in [(12,9),(14,10),(16,11),(18,12)]:
            p = Problem(c,lmax,nr)
            rows = []
            for i,(k,shape) in enumerate(branches):
                r, vec = select(p,shape,k)
                if r["previous_fluid_overlap"] < .98:
                    raise ValueError("loss of mode identity on refinement")
                rows.append(r)
                branches[i] = (r["kappa"],vec)
            fine.append(dict(C=c,lmax=lmax,radial_basis=nr,modes=rows,
                             min_metric_inertia=float(eigh(p.I+p.correction,eigvals_only=True)[0]),
                             max_metric_inertia=float(eigh(p.I+p.correction,eigvals_only=True)[-1])))
        checks.append(enriched_checks(c,p,branches))
    return dict(schema=1, branch_order=["secondary","sectoral"],sequence=sequence,
                refinement=fine,enriched_checks=checks)


def enriched_checks(c,small,branches):
    # Embed the fully formed displacement, with independently reconstructed V,
    # into a larger space by the bare fluid kinetic inner product.
    big = Problem(c,22,15)
    B = big.shapes(np.eye(len(big.I)))
    Me = big.I+big.correction
    target = (.4313,.5907) if c==.15 else (.4206,.5796)
    vals, vecs, _ = big.solve()
    qcheck = Problem(c,18,12,radial_order=92,angular_order=60)
    qval, qvec, _ = qcheck.solve()
    independent = Problem(c,18,12,independent_background=True)
    ivals, ivecs, _ = independent.solve()
    ishapes = independent.shapes(ivecs)
    ishapes /= np.linalg.norm(ishapes,axis=0)
    rows = []
    for j,(k,shape) in enumerate(branches):
        expand = np.pad(shape, (0,len(B)-len(shape)))
        b = B.T @ expand
        def defect(frequency):
            r = big.K@b-frequency*Me@b
            return float(np.sqrt((r @ solve(Me,r,assume_a="pos"))/(b@Me@b)))
        projection = float(np.linalg.norm(B@b-expand))
        overlaps = abs((b@vecs)/np.linalg.norm(vecs,axis=0))
        i = np.argmax(overlaps)
        in_band = abs(vals-target[j])<=.001*target[j]
        # Transfer physical profiles without the old quadrature weights,
        # then normalize them in the quadrature used for this independent run.
        offset = 0
        new_shape = []
        for kind,l in small.profiles:
            a = small.B if kind=="W" else l*(l+1)
            aq = qcheck.B if kind=="W" else l*(l+1)
            sl = slice(offset, offset+len(small.x))
            field = shape[sl]/np.sqrt(small.weight*a)
            new_shape.extend(BarycentricInterpolator(small.x,field,rng=0)(qcheck.x)*
                             np.sqrt(qcheck.weight*aq))
            offset += len(small.x)
        new_shape = np.asarray(new_shape)/np.linalg.norm(new_shape)
        qshapes = qcheck.shapes(qvec)
        qoverlap = abs(new_shape @ qshapes)/np.linalg.norm(qshapes,axis=0)
        iq = np.argmax(qoverlap)
        icorr = abs(shape @ ishapes)
        ii = np.argmax(icorr)
        if icorr[ii]<.99999 or abs(ivals[ii]-k)>1e-8:
            raise ValueError("independent radius-coordinate equilibrium comparison")
        rr = dict(enriched_kappa=float(vals[i]),source_kappa=target[j],
                  independent_background_kappa=float(ivals[ii]),
                  independent_background_overlap=float(icorr[ii]),
                  enriched_overlap=float(overlaps[i]),embedding_error=projection,
                  enriched_at_ritz=defect(k),enriched_at_published=defect(target[j]),
                  candidates_in_source_band=int(np.sum(in_band)),
                  largest_source_band_overlap=float(max(overlaps[in_band],default=0.)),
                  independent_quadrature_kappa=float(qval[iq]),
                  independent_quadrature_overlap=float(qoverlap[iq]))
        if overlaps[i]<.99 or qoverlap[iq]<.99 or projection>1e-8:
            raise ValueError(f"branch or embedding failure {rr}")
        rows.append(rr)
    return dict(C=c, lmax=22, radial_basis=15, independent_background=independent.ivp, modes=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    opts = parser.parse_args()
    result = study()
    opts.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(result["refinement"][-1])
