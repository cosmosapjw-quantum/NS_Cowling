"""Full-GR polar LD/chemical-imbalance core BVP for a declared research EOS.

Gualtieri et al., arXiv:1404.7512, Eqs. (49)-(57), Appendix A.
Dimensionless x=r/R, w=omega R/c, k=GM omega/c^3. Chemical potential
is measured in units of the baryon surface rest energy. exp(-i omega t).
Finite mobility at the impermeable core edge; no thermal-edge extrapolation.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.linalg import eigh
from scipy.integrate import trapezoid

from .background import solve_background
from .contours import SpectralWindow
from .polar import coefficients
from .radial import KRPolytrope
from .spectrum import StellarMatching


@dataclass(frozen=True)
class CoreMaterial:
    """Energy E=E0(n)+S/(2n)*(ne-n*x_eq(n))**2, at beta equilibrium."""
    slope: float
    sound: float
    edge: float = .8
    stiffness: float = .4
    edge_fraction: float = .10

    def __post_init__(self):
        if not (0 < self.edge < 1 and 0 < self.sound < 1 and self.stiffness>0 and
                0 < self.edge_fraction < 1 and np.isfinite(self.stiffness) and np.isfinite(self.slope)):
            raise ValueError("physical core material required")

    @staticmethod
    def entrainment_matrix(n,mu,xe,y):
        """One explicit positive matrix with the prescribed Schur mobility.

        Normalized Y has number-density/chemical-potential units. The source
        BVP depends only on the Schur complement, so these individual entries
        are a constructive choice, not unique microphysical inference.
        """
        if min(n,mu,xe,y)<=0 or xe>=1 or not np.isfinite([n,mu,xe,y]).all():
            raise ValueError("invalid entrainment state")
        yp=.25*min(xe,y/(1+y))*n/mu
        ynp=-.05*yp
        yn=n/(mu*(1+y))+ynp*ynp/yp
        return np.array([[yn,ynp],[ynp,yp]])

    def thermodynamics(self, q, h, n_edge):
        # n is rest energy density in the normalized G07 pressure units.
        x,u,e,p,phi,la,gx,gp,L,chi = q
        mu = math.exp(h)
        n = (e+p)/mu
        xe = self.edge_fraction+self.slope*math.log(n/n_edge)
        if not 0<xe<1:
            raise ValueError("composition outside physical interval")
        frozen = chi + self.stiffness*self.slope**2/mu
        # Acoustic eigenvalues have product chi*c_rel^2 and sum
        # chi_frozen+c_rel^2 in the local inertial background.
        tr = frozen+self.sound**2
        disc = (frozen-self.sound**2)**2+4*(frozen-chi)*self.sound**2
        if (tr+math.sqrt(disc))/2 >= 1:
            raise ValueError("acausal local sound cone")
        y = xe**2*self.stiffness/(mu*self.sound**2)
        return mu,n,xe,y,frozen

    def rhs(self,l,w,Hc,q,h,n_edge,state,locked=False):
        mu,n,xe,y,frozen=self.thermodynamics(q,h,n_edge)
        qf=q.copy()
        qf[-1]=frozen
        f,h0,V=coefficients(l,w,Hc,qf,state[:4])
        if locked:
            return f
        x,u,e,p,phi,la,gx,gp,L,chi=q
        D,U=state[4:]  # U=x*D'
        X=Hc*state[3]
        # calX/(gamma P) and the last bracket of Eq.(57) after
        # cancellation of gamma2/gamma3, including its slope=0 limit.
        compression=(X+self.slope*n*D)/(n*mu*chi)
        f[2]+=math.exp(la-phi)*x*x*(compression-X/(n*mu*frozen))
        driving=D+self.stiffness*self.slope*compression
        dlogh=x*gx*(1-1/chi)
        dlog=dlogh-L
        angular=-math.expm1(2*la)*l*(l+1)
        fU=-(2*l+1+x*dlog)*U-(angular+l*x*dlog)*D
        fU-=x*x*math.exp(2*la-2*phi)*w*w/self.sound**2*driving
        return np.vstack([f,U,fU]) if state.ndim==2 else np.r_[f,U,fU]


def transfer(grid, matrices, w, y):
    a=matrices[0]+w*w*matrices[1]+matrices[2]/(w*w)
    rows=[y]
    for j,dh in enumerate(np.diff(grid)):
        b,m,e=a[2*j:2*j+3]
        f1=b@y
        f2=m@(y+.5*dh*f1)
        f3=m@(y+.5*dh*f2)
        f4=e@(y+dh*f3)
        y=y+dh*(f1+2*f2+2*f3+f4)/6
        rows.append(y)
    return np.asarray(rows)


class CoupledCore:
    """Fixed-mesh shooting, six amplitudes with physical outgoing matching."""
    def __init__(self,star,material,*,steps=192,locked=False):
        if star.eos.kind!="kr_energy_polytrope" or star.eos.index!=1:
            raise ValueError("research fixture requires smooth KR energy polytrope n=1")
        if type(steps) is not int or steps<48:
            raise ValueError("at least 48 steps per region")
        self.star,self.material,self.locked=star,material,locked
        self.match=m=StellarMatching(star,SpectralWindow(.11247-.00006j,.014,2,"polar"),
            center=.0015,surface=1e-4,match=.45,angle=1.5)
        self.p=m.inside
        q=star.state_at_radius(material.edge*star.radius_km)
        if not m.hs<q.h<m.hi:
            raise ValueError("interface must be between regular endpoint cuts")
        self.nedge=(q.epsilon+q.pressure)*star.radius_km**2/math.exp(q.h)
        self.grids=[star.central_h-np.geomspace(star.central_h-m.hi,star.central_h-q.h,steps+1),
                    np.geomspace(m.hs,q.h,steps+1)]
        self.points=[]
        self.matrices=[]
        self.interpolation_error=0.
        self.operator_builds=0
        self.stages=0
        self.frequency_calls=0
        for region,grid in enumerate(self.grids):
            hpoints=np.empty(2*steps+1)
            hpoints[::2]=grid
            hpoints[1::2]=.5*(grid[:-1]+grid[1:])
            points=[]
            aa=[]
            for i,h in enumerate(hpoints):
                pt=star.state_at_enthalpy(float(h))
                qv=self.p.q(pt)
                if i%2==0:
                    points.append((pt,qv))
                n=4 if locked or region==1 else 6
                eye=np.eye(n,dtype=complex)
                def block(w):
                    self.operator_builds+=1
                    if region==0:
                        f=material.rhs(2,w,self.p.Hc,qv,h,self.nedge,eye,locked)
                    else:
                        f=coefficients(2,w,self.p.Hc,qv,eye)[0]
                    return -f/(pt.r_km*pt.dPhi_dr)
                # A=A0+A2*w^2+Aminus2/w^2 from the algebraic V chart.
                b1,b2,b4=block(1.),block(np.sqrt(2.)),block(2.)
                minus2=(b4-3*b2+2*b1)/.75
                plus2=b2-b1+.5*minus2
                a0=b1-plus2-minus2
                aa.append([a0,plus2,minus2])
                if i%max(1,steps//6)==0:
                    w=.58-.001j
                    direct=block(w)
                    self.interpolation_error=max(self.interpolation_error,float(
                        np.linalg.norm(a0+plus2*w*w+minus2/w**2-direct)/np.linalg.norm(direct)))
            self.points.append(points)
            self.matrices.append(np.asarray(aa).transpose(1,0,2,3))
        if self.interpolation_error>1e-9:
            raise ValueError("operator frequency reconstruction failed")

    def center(self,w,omega):
        p=self.p
        b=p.center_coefficients(omega,order=0)[0]
        size=4 if self.locked else 6
        B=np.zeros((size,2 if self.locked else 3),complex)
        B[:4,:2]=b
        if not self.locked:
            B[4,2]=1.
        eye=np.eye(size,dtype=complex)
        def block(x):
            self.operator_builds+=1
            pt=self.star.state_at_radius(float(x*self.star.radius_km))
            q=p.q(pt) if x else p.q_center()
            return self.material.rhs(2,w,p.Hc,q,pt.h,self.nedge,eye,self.locked)
        A0=block(0.)
        xs=np.array([.004,.007,.01])
        scaled=np.stack([(block(x)-A0)/x**2 for x in xs])
        A2=np.linalg.solve(np.vander(xs**2,3,increasing=True),scaled.reshape(3,-1))[0].reshape(size,size)
        if np.linalg.norm(A0@B)>1e-9*np.linalg.norm(B):
            raise ValueError("center leading regularity failed")
        return B+self.match.center**2*np.linalg.solve(2*eye-A0,A2@B)

    def frames(self,k,method="collocation"):
        m=self.match
        self.frequency_calls+=1
        self.stages+=4*sum(len(g)-1 for g in self.grids)
        om=k*m.scale
        w=self.p.frequency(om)
        core=transfer(self.grids[0],self.matrices[0],w,self.center(w,om))
        surf,raw=self.p._surface_basis(om,m.hs,1)
        env=transfer(self.grids[1],self.matrices[1],w,surf)
        S=np.column_stack([self.p.surface_state_to_master(c,om) for c in raw.T])
        if method=="collocation":
            v=m.ext.collocation(om,m.R,theta=1.5,points=72,scale=15.)["state"].copy()
        elif method=="ray":
            v=m.ext.contour(om,m.R,theta=1.5,endpoint=240.,rtol=1e-9)["state"].copy()
        else:
            raise ValueError(method)
        v[1]/=self.star.compactness
        nc=core.shape[2]
        M=np.zeros((nc+3,nc+3),complex)
        M[:4,:nc]=core[-1,:4]
        M[:4,nc:]=-env[-1]
        if not self.locked:
            M[4,:nc]=core[-1,5]+2*core[-1,4]
        M[-1,nc:]=S[0]*v[1]-S[1]*v[0]
        return M,core,env

    def mode(self,seed,method="collocation",*,profile=False):
        # Complex secant on a fixed raw frame. Cap work; always retain the
        # matrix residual and root flag for a failed search.
        z0=complex(seed)
        k=z0+1.e-6
        d0=np.linalg.det(self.frames(z0,method)[0])
        M,core,env=self.frames(k,method)
        success=False
        for _ in range(8):
            d=np.linalg.det(M)
            if d==d0:
                break
            dz=d*(k-z0)/(d-d0)
            if abs(dz)<1.e-11:
                success=True
                break
            if abs(k-dz-seed)>.025:
                break
            z0,d0,k=k,d,k-dz
            M,core,env=self.frames(k,method)
        return self.character(k,M,core,env,root_success=success,profile=profile)

    def character(self,k,M,core,env,*,root_success=False,profile=False):
        """Extract the physical matter fields at one already computed frequency."""
        scale=np.linalg.norm(M,axis=0)
        if self.material.slope==0. and not self.locked:
            # Pure counter-motion gives an identically zero *column* at
            # its eigenvalue. Normalizing by its residual erases the null.
            scale[2]=1.
        _,sv,vh=np.linalg.svd(M/scale)
        a=vh[-1].conj()/scale
        c,o=core@a[:-3],env@a[-3:]
        e_b=e_s=0.
        wave=[]
        w=k/self.star.compactness
        for j,Y in enumerate((c,o)):
            eb=[];es=[];xx=[]
            sector_profile=[]
            for (pt,q),v in zip(self.points[j],Y):
                x,u,e,p,phi,la,*_=q
                V=coefficients(2,w,self.p.Hc,q,v[:4])[2]
                weight=(e+p)*math.exp(la-phi)*x**4
                xx.append(x)
                eb.append(weight*(abs(v[2])**2+6*abs(V)**2))
                ew=0.
                ys=0.
                Ws=Vs=0j
                if not self.locked and j==0:
                    mu,n,xe,y,_=self.material.thermodynamics(q,pt.h,self.nedge)
                    fac=math.exp(phi)*xe/(mu*y*w*w)
                    Ws=fac*math.exp(-la)*(v[5]+2*v[4])
                    Vs=-fac*v[4]
                    ys=math.sqrt(y)
                    ew=weight*y*(abs(Ws)**2+6*abs(Vs)**2)
                es.append(ew)
                if profile:
                    sector_profile.append(math.sqrt(weight)*np.array([v[2],np.sqrt(6)*V,
                                              ys*Ws,np.sqrt(6)*ys*Vs]))
            if profile:
                wave.append((np.array(xx),np.array(sector_profile)))
            e_b+=abs(trapezoid(eb,xx))
            e_s+=abs(trapezoid(es,xx))
        mm=np.linalg.norm(M@a)/(np.linalg.norm(M)*np.linalg.norm(a))
        # Rowwise denominator retains residuals even as an entire sector decouples.
        denom=np.maximum(np.linalg.norm(M,axis=1)*np.linalg.norm(a),1e-300)
        edge=c[-1]
        # The decoupled scalar flux row may itself vanish at a true mode;
        # compare its two traction terms before cancellation.
        relative_flux=None if self.locked else float(abs(edge[5]+2*edge[4])/
                max(np.max(abs(c[:,5])+2*abs(c[:,4])),np.finfo(float).tiny))
        result=dict(k=[k.real,k.imag],relative_flux_defect=relative_flux,relative_energy=float(e_s/(e_s+e_b)),matrix_residual=float(mm),
            row_residuals=(np.abs(M@a)/denom).tolist(),sigma_min=float(sv[-1]),sigma_next=float(sv[-2]),
            root_success=root_success,scaled_det_abs=float(abs(np.linalg.det(M/scale))),
            matrix_frequency_interpolation_error=self.interpolation_error)
        return (result,wave) if profile else result


def kr3_background():
    eos=KRPolytrope(100.,1.)
    return solve_background(eos,central_h=eos.central_h_from_density(3.))



def independent_counter_spectrum(star,material,*,degree=10,points=60):
    """Conforming weak form for physical chemical potential x^ell D.
    Regular center, natural impermeable outer flux. Only the decoupled EOS.
    """
    from numpy.polynomial.legendre import leggauss, Legendre
    if material.slope!=0:
        raise ValueError("scalar block requires zero composition slope")
    t,g=leggauss(points)
    x=material.edge*(t+1)/2
    g=g*material.edge/2
    # B=-S/n, h=e^Phi*n*u²/S. S cancels from the weak form.
    bulk=[];potential=[];weight=[]
    for v in x:
        pt=star.state_at_radius(float(v*star.radius_km))
        n=(pt.epsilon+pt.pressure)*star.radius_km**2/math.exp(pt.h)
        h=math.exp(pt.Phi)*n*material.sound**2
        bulk.append(v*v*h*math.exp(-pt.Lambda))
        potential.append(6*h*math.exp(pt.Lambda))
        weight.append(v*v*n*math.exp(pt.Lambda-pt.Phi))
    basis=[];deriv=[]
    for j in range(degree):
        P=Legendre.basis(j)
        basis.append(x*x*P(t))
        deriv.append(2*x*P(t)+x*x*P.deriv()(t)*2/material.edge)
    b=np.array(basis);a=np.array(deriv)
    K=(a*(g*bulk))@a.T+(b*(g*potential))@b.T
    I=(b*(g*weight))@b.T
    vals=eigh(K,I,subset_by_index=[0,2],eigvals_only=True)
    return np.sqrt(vals)*star.compactness
