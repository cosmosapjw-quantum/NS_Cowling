"""G13 extraction of finite-star profiles from actual G07/G12 frames.
The profile is assembled from the null vector of the full matching matrix.
No frequency-sorted synthetic profile or separately normalized channels.
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from .lowfreq import AllVPolarMatching
from .spectrum import StellarMatching
from .mode_identity import polar_diagnostics,quadrature_weights,need,local_adjoint_condition
from .exterior import line_distance
from .operators import C_KM

class ProfiledPolarMatching(AllVPolarMatching):
    """Dense low-V frame at a fixed declared nonzero-frequency window."""
    def __init__(self,*a,**kw):
        super().__init__(*a,**kw);self.frames={}
    def _polar_frames(self,omega):
        p=self.inside;b=self.b;w=p.frequency(omega)
        inn=p.low_center_basis(omega,self.center*self.R)@self.basis_change
        out,raw=self.surface_basis_V(omega)
        def ivp(h0,y0):
            shape=y0.shape
            def rhs(h,y):
                self._cap();q=b.state_at_enthalpy(float(h))
                f=p.low_scaled(q,w,y.reshape(shape))[0]
                return (-f/(q.r_km*q.dPhi_dr)).reshape(-1)
            s=solve_ivp(rhs,(h0,self.hm),y0.reshape(-1),method="DOP853",rtol=self.rtol,
                 atol=self.rtol*1e-4,max_step=b.central_h*self.step,dense_output=True)
            need(s.success and s.t[-1]==self.hm and np.isfinite(s.y).all(),"UNRESOLVED profile frame")
            return s
        i=ivp(self.hi,inn);o=ivp(self.hs,out)
        # The key is the exact omega passed by matching_matrix.
        self.frames[complex(omega)]=(i,o,raw)
        S=np.column_stack([p.surface_state_to_master(raw[:,j],omega) for j in range(3)])
        return i.y[:,-1].reshape(4,2),o.y[:,-1].reshape(4,3),S
    def profile_at(self,k,*,points=65,bounds=(.01,.99)):
        need(17<=points<=257 and self.center<bounds[0]<bounds[1]<1.,"finite sampled profile")
        om=complex(k)*self.scale;res=self.residual(k)
        i,o,raw=self.frames[complex(om)];a=res["amplitudes"]
        b=self.b;p=self.inside
        grid=np.linspace(*bounds,points);rows=[]
        for x in grid:
            q=b.state_at_radius(float(x*self.R));h=q.h
            need(self.hs<=h<=self.hi,"profile outside computed cuts")
            y=i.sol(h).reshape(4,2)@a[:2] if h>=self.hm else o.sol(h).reshape(4,3)@a[2:]
            f,H0,X=p.low_scaled(q,p.frequency(om),y)
            rows.append((q,H0,X,y))
        H=np.array([(q.epsilon+q.pressure)*self.R**2 for q,*_ in rows])
        phi=np.array([q.Phi for q,*_ in rows]);la=np.array([q.Lambda for q,*_ in rows])
        chi=np.array([p.chi(q) for q,*_ in rows]);ce=np.array([q.chi_eq for q,*_ in rows])
        g=np.array([q.dPhi_dr*self.R for q,*_ in rows])
        h0=np.array([z[1] for z in rows]);X=np.array([z[2] for z in rows]);Y=np.array([z[3] for z in rows])
        diag=polar_diagnostics(grid,H,phi,la,chi,ce,g,h0,Y[:,1],Y[:,0],Y[:,2],Y[:,3],X,p.Hc,p.frequency(om),p.ell)
        # Preserve raw amplitudes and actual background samples. Do not use
        # arbitrary exterior normalization as a cross-star profile norm.
        return dict(x=grid,raw=Y,H0=h0,Xs=X,H=H,Phi=phi,Lambda=la,chi=chi,chi_eq=ce,g=g,
            diagnostics=diag,profile=diag["fluid_profile"],metric_profile=diag["metric_profile"],
            master=res["interior_master"],outgoing=res["exterior_master"],residual=res,
            common_domain=list(bounds),transport="areal_fraction_kinetic_half_density")
    def adjoint_at(self,k,h=1e-6):
        A=self.matching_matrix(k);D=(self.matching_matrix(k+h)-A)/h
        # Fixed positive scaling on both A and derivative. This is a local
        # numerical pencil diagnostic, not a derivative of a scaled contour.
        scale=np.linalg.norm(A,axis=0)
        return local_adjoint_condition(A/scale,D/scale)

def axial_profile(op,k,*,points=65,bounds=(.01,.99)):
    """Metric-only master profile on the star, no divergent exterior L2."""
    o=op.inside;om=complex(k)*op.scale
    need(op.parity=="axial" and not op.b.crossings,"smooth axial profile scope")
    a=o.propagate_regular(om,r0_fraction=op.center,rtol=op.rtol,mesh=max(32,op.mesh),
        profile_points=min(257,2*points-1),max_evaluations=max(1,op.max_operator-op._used()))
    x=np.array([r["x"] for r in a["profile"]]);Y=np.array([r["state"] for r in a["profile"]])
    z=np.linspace(*bounds,points)
    need(z[0]>=x[0] and z[-1]<=x[-1],"no extrapolation")
    V=np.column_stack([np.interp(z,x,Y[:,j].real)+1j*np.interp(z,x,Y[:,j].imag) for j in range(2)])
    # Fixed dimensionless Z and P/(1+|w|) for a local chart; use
    # Z alone as comparison coordinate to avoid frequency-specific weights.
    q=quadrature_weights(z)
    F=np.array([o.coeff(float(t))[0] for t in z])
    metric=V[:,0]*np.sqrt(q/F)
    return dict(x=z,raw=V,profile=metric,master=a["surface_state"],outgoing=op.cache[complex(k)]["exterior"],
        residual=line_distance(a["surface_state"],op.cache[complex(k)]["exterior"]),
        common_domain=list(bounds),transport="areal_fraction_tortoise_half_density",
        fluid_covariant_velocity_zero_by_equation=True,
        scope="finite-star axial master norm, not full-space QNM norm")
