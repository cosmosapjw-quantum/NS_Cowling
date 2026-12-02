"""Two-jump, self-bound CSS spectral adapters for the public G17 contract."""
import math

import numpy as np
from scipy.optimize import brentq

from .background import BackgroundEOS, NativeKernel, solve_background
from .contracts import complex_of, make_mode, need, quantity
from .contours import SpectralWindow, root_count
from .exterior import ExteriorProblem, NativeExteriorKernel, line_distance
from .interfaces import InterfaceLaw, LayeredPolar, LayeredRadial, NativeJunctionKernel, junction_matrix
from .operators import C_KM
from .polar import NativePolarKernel
from .spectrum import solve_window


CSS_FIELDS = ("surface_energy", "surface_density", "transition_h", "energy_jumps", "sound_speeds", "h_max")


def preflight(case):
    b,p,s,a = (case[k] for k in ("background","perturbation","spectral_domain","accuracy"))
    if not all(k in b for k in CSS_FIELDS) or "conversion" not in p:
        return "CSS requires an explicit complete EOS and one conversion law per interface, ordered center outward"
    if p.get("rotation") is not None or p.get("coupling") is not None or p["closure"] != "equilibrated":
        return "two-jump CSS adapter requires a spherical equilibrated fluid"
    if s["kind"] == "interface_radial_bracket" and p["sector"]=="radial" and p["ell"]==0 and p["boundary"]=="free_surface":
        unused = {"method","angle","collocation_points","chart","count_n","match","surface"} & set(a)
    elif s["kind"] == "complex_disk" and p["sector"]=="polar" and p["ell"]==2 and p["boundary"]=="retarded_outgoing" and s["sheet"]=="retarded_right_upper_ray":
        unused = {"match","surface","step"} & set(a)
        if a.get("chart","LD") != "LD":
            return "CSS polar determinant requires the LD chart"
    else:
        return "two-jump CSS supports signed radial brackets and quadrupolar retarded disks"
    return "unsupported CSS controls: "+",".join(sorted(unused)) if unused else None


def background(config, accuracy, build):
    eos = BackgroundEOS.piecewise_css(**{key:config[key] for key in CSS_FIELDS})
    return solve_background(eos, central_h=config["central_h"], rtol=config.get("rtol",1e-10),
                            max_step_h=config.get("max_step_h",.003), max_evaluations=accuracy["operator_budget"],
                            native_kernel=NativeKernel(build["path"]) if build else None)


class OperatorBudget:
    def __init__(self, available, frequencies):
        self.limit = available
        self.evaluations = 0
        self.frequency_limit = frequencies
        self.frequencies = 0

    def spend(self, n):
        need(self.evaluations+n <= self.limit, "RESOURCE_LIMIT CSS operator evaluations")
        self.evaluations += n

    def frequency(self):
        need(self.frequencies < self.frequency_limit, "RESOURCE_LIMIT CSS frequency evaluations")
        self.frequencies += 1


def _radial(star, laws, domain, a, build, budget, plain):
    jn = NativeJunctionKernel(build["path"]) if build else None
    op = LayeredRadial(star,"equilibrated",laws,native_junction=jn)
    controls = dict(center_fraction=a.get("center",.002),rtol=a["rtol"],step=a.get("step",.035),
                    budget=budget.limit)
    def block(z):
        budget.frequency()
        return op.block(z, **controls)
    try:
        lam = brentq(lambda z:block(z)["determinant"], domain["lower"], domain["upper"],
                     xtol=2e-10, rtol=1e-10)
        info = block(lam)
        budget.frequency()
        transfer = op.transfer(lam, **controls)
    finally:
        budget.evaluations = op.evaluations
    need(info["relative_singular_value"]<1e-7 and abs(transfer["determinant"])<1e-5,
         "NUMERICALLY_UNRESOLVED two-jump radial root")
    sigma = lam*(C_KM/star.radius_km)**2
    need(sigma > 0, "signed root outside stable-mode scope; neutral/growth uncertainty unavailable")
    info.update(transfer_residual=abs(transfer["determinant"]), frequency_evaluations=budget.frequencies)
    mode = make_mode("interface-radial","radial",0,0,quantity(math.sqrt(sigma),0.,"rad/s"),
                     root_status="SIGNED_RADIAL_ROOT_VALIDATED",rate_status="ABSENT_BY_MODEL",imag_error=0.,
                     signed_omega2=quantity(sigma,None,"rad2/s2"), evidence=plain(info))
    return dict(modes=[mode], regions=[dict(id="bracket",status="INCOMPLETE_WINDOW",count=None,
        recovered=1,reason="sign bracket plus two-jump transfer check; no completeness count",domain=domain)])


class _PolarFrame:
    """Raw 2x2 determinant in fixed phase-local log-radius RK4 frames."""
    def __init__(self,b,laws,a,window,build,budget):
        self.b,self.laws,self.a,self.budget = b,laws,a,budget
        path = build["path"] if build else None
        self.op = LayeredPolar(b,"equilibrated",2,native=NativePolarKernel(path) if path else None,
                               junction_native=NativeJunctionKernel(path) if path else None)
        self.ext = ExteriorProblem.from_background(b,2,"polar",native=NativeExteriorKernel(path) if path else None)
        self.method = a.get("method","complex_contour")
        self.angle = a.get("angle",1.)
        self.n = a["mesh"]
        self.cut = a.get("center",.002)
        self.points = a.get("collocation_points",96)
        k = window.center
        need((k*np.exp(1j*self.angle)).imag-window.radius > .03*(abs(k)+window.radius),
             "UNRESOLVED_OUTGOING: entire CSS disk must lie on the decaying ray")
        self.endpoint = max(70.,32/(abs(k)-window.radius))
        self.length = max(3.,2/abs(k))
        self.grids = []
        bounds = [self.cut*b.radius_km] + [law.radius for law in laws] + [b.radius_km]
        need(all(hi>lo for lo,hi in zip(bounds,bounds[1:])), "invalid CSS center or phase ordering")
        # The LD coefficient matrix is exactly Laurent-linear in w^2.
        ss = np.array([.5,1.,2.])
        inverse = np.linalg.inv(np.column_stack([1/ss,np.ones(3),ss]))
        eye = np.eye(4,dtype=complex)
        for phase,(lo,hi) in enumerate(zip(bounds,bounds[1:])):
            nodes = np.geomspace(lo,hi,2*self.n+1)
            nodes[[0,-1]] = [lo,hi]
            terms = []
            for j,r in enumerate(nodes):
                side = ("low" if j==0 and phase>0 else
                        ("high" if phase<len(laws) else "interior") if j==2*self.n else None)
                q = self.op.q(b.state_at_radius(float(r),side=side))
                budget.spend(12)
                values = [self.op._scaled(q,np.sqrt(z),eye)[0] for z in ss]
                terms.append(np.einsum("ab,bij->aij",inverse,values))
            self.grids.append((math.log(hi/lo)/self.n,np.stack(terms)))

    def exterior(self,k,method):
        omega=k*C_KM/self.b.mass_geom_km
        remaining=self.budget.limit-self.budget.evaluations
        if method=="complex_contour":
            before=self.ext.evaluations
            try:
                z=self.ext.contour(omega,self.b.radius_km,theta=self.angle,endpoint=self.endpoint,
                                   order=16,rtol=self.a["rtol"],budget=remaining)
            finally:
                self.budget.spend(self.ext.evaluations-before)
        else:
            self.budget.spend(self.points+1)
            z=self.ext.collocation(omega,self.b.radius_km,theta=self.angle,points=self.points,scale=self.length)
        v=z["state"].copy()
        v[1]/=self.b.compactness
        return v

    def matrix(self,k,method):
        self.budget.frequency()
        omega=k*C_KM/self.b.mass_geom_km
        w=self.op.frequency(omega)
        self.budget.spend(16)
        y=self.op.regular_basis(omega,self.cut*self.b.radius_km)
        for j,(step,terms) in enumerate(self.grids):
            matrices=terms[:,0]/w**2+terms[:,1]+terms[:,2]*w**2
            self.budget.spend(8*self.n)
            for i in range(self.n):
                left,mid,right=matrices[2*i:2*i+3]
                z1=left@y
                z2=mid@(y+step*z1/2)
                z3=mid@(y+step*z2/2)
                z4=right@(y+step*z3)
                y+=step*(z1+2*z2+2*z3+z4)/6
            if j<len(self.laws):
                y=junction_matrix(omega,self.op,self.laws[j])@y
        master=np.column_stack([self.op.surface_state_to_master(v[:2],omega) for v in y.T])
        v=self.exterior(k,method)
        return np.vstack([y[3],master[0]*v[1]-master[1]*v[0]])

    def validate(self,k,tile,multiplicity):
        self.budget.frequency()
        omega=k*C_KM/self.b.mass_geom_km
        before=self.op.operator_evaluations
        try:
            z=self.op.solve_layered(omega,self.laws,center_fraction=self.cut,rtol=self.a["rtol"],
                                    max_step_fraction=.025,max_evaluations=self.budget.limit-self.budget.evaluations)
        finally:
            self.budget.spend(self.op.operator_evaluations-before)
        alternate="compactified_collocation" if self.method=="complex_contour" else "complex_contour"
        mismatch=line_distance(z["master"],self.exterior(k,alternate))
        geometry=max(z["surface"]["geometry_relative"],max(max(j[x] for x in
                     ("fluid_relative","flux_relative","geometry_relative")) for j in z["interfaces"]))
        return dict(accepted=bool(multiplicity==1 and mismatch<2e-6 and geometry<1e-8),
                    alternate_outgoing=mismatch,interface_surface_residual=geometry,
                    block_residual=z["match_relative"],alternate=alternate)


def solve(star,p,domain,a,build,budget,plain):
    laws=[InterfaceLaw.from_background(star,i,t) for i,t in enumerate(p["conversion"])]
    need(len(star.crossings)==len(laws)==2,"both declared CSS transitions must be inside star")
    if domain["kind"]=="interface_radial_bracket":
        return _radial(star,laws,domain,a,build,budget,plain)
    win=SpectralWindow(complex_of(domain["center"],"Momega"),domain["radius"],2,"polar",domain["sheet"])
    frame=_PolarFrame(star,laws,a,win,build,budget)
    n=a.get("count_n",4)
    report=solve_window(lambda k:np.linalg.det(frame.matrix(k,frame.method)),win,
                        seeds=[complex_of(x,"Momega") for x in domain["seeds"]],n=n,
                        budget=a["frequency_budget"],validator=frame.validate)
    status=report.status
    count=report.counts["parent"].get("zero_count")
    alternate_empty=None
    if status=="COUNT_MATCHED_NUMERICALLY" and count==0:
        alt="compactified_collocation" if frame.method=="complex_contour" else "complex_contour"
        alternate_empty=root_count(lambda k:np.linalg.det(frame.matrix(k,alt)),win,n=n,budget=a["frequency_budget"])
        if alternate_empty.get("zero_count")!=0:
            status="INCOMPLETE_WINDOW"
    modes=[]
    for i,row in enumerate(report.roots):
        omega=row["z"]*C_KM/star.mass_geom_km
        modes.append(make_mode("interface-polar-"+str(i),"polar",2,p["m"],quantity(omega.real,omega.imag,"rad/s"),
                      root_status="COUNT_MATCHED_NUMERICALLY" if status=="COUNT_MATCHED_NUMERICALLY" else "LOCAL_ROOT_VALIDATED",
                      multiplicity=row["multiplicity"],evidence=plain(row)))
    return dict(modes=modes,regions=[dict(id="disk",status=status,count=count,
                recovered=sum(x["multiplicity"] for x in modes),domain=domain,reason="finite CSS interface disk",
                evidence=plain(dict(report=report,alternate_empty=alternate_empty,frequency_calls=budget.frequencies)))])
