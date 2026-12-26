"""Conforming P2 radial Sturm-Liouville discretization; signed eigenvalues.

The unknown is y=zeta/x^3, as in the P1 operator. No artificial Dirichlet
surface constraint; natural flux at the vanishing-density endpoint.
Finite-grid diagnostics are not a rigorous spectral bound.
"""
import numpy as np
from scipy.linalg import eigh
from .radial import RadialProblem,need

def assemble_p2(problem,mesh,n_max,quadrature=8,*,surface_graded=False):
    need(isinstance(problem,RadialProblem),"typed radial problem")
    need(type(mesh) is int and max(12,n_max+3)<=mesh<=512 and type(n_max) is int and 0<=n_max<=20,"P2 controls")
    need(type(quadrature) is int and 6<=quadrature<=16,"quadrature")
    K=np.zeros((2*mesh+1,2*mesh+1));M=np.zeros_like(K)
    tt,ww=np.polynomial.legendre.leggauss(quadrature)
    # A vanishing surface sound speed resolves high orders poorly on
    # uniform x. Use uniform sqrt(1-x) edges, keeping P2 polynomials in x.
    need(type(surface_graded) is bool,"P2 grading flag")
    edges=np.linspace(0.,1.,mesh+1)
    if surface_graded:
        edges=1.-(1.-edges)**2
    for i in range(mesh):
        dx=edges[i+1]-edges[i] if surface_graded else 1./mesh
        ke=np.zeros((3,3));me=np.zeros_like(ke)
        for t,w in zip(tt,ww):
            a=(1+t)/2;x=edges[i]+a*dx if surface_graded else (i+a)*dx
            p,Q,W=problem.coeff(problem.background.state_at_radius(float(x*problem.R)))
            N=np.array([2*a*a-3*a+1,4*a*(1-a),2*a*a-a])
            dN=np.array([4*a-3,4-8*a,4*a-1])/dx
            z=x**3*N;dz=3*x*x*N+x**3*dN
            ke+=(p*np.outer(dz,dz)-Q*np.outer(z,z))*w*dx/2
            me+=W*np.outer(z,z)*w*dx/2
        sl=slice(2*i,2*i+3);K[sl,sl]+=ke;M[sl,sl]+=me
    need(np.isfinite(K).all() and np.isfinite(M).all() and np.all(M.diagonal()>0),"P2 assembly")
    return K,M

def p2_spectrum(problem,mesh,n_max,quadrature=8,*,surface_graded=False):
    K,M=assemble_p2(problem,mesh,n_max,quadrature,surface_graded=surface_graded)
    s=1/np.sqrt(M.diagonal());k=K*s[:,None]*s[None,:];m=M*s[:,None]*s[None,:]
    vals,vec=eigh(k,m,subset_by_index=[0,n_max],driver="gvx")
    vec=s[:,None]*vec
    nodes=[];res=[]
    for lam,v in zip(vals,vec.T):
        keep=v[abs(v)>max(abs(v))*1e-10]
        nodes.append(int(np.count_nonzero(keep[:-1]*keep[1:]<0)))
        kv=K@v;mv=M@v
        res.append(float(np.linalg.norm(kv-lam*mv)/(np.linalg.norm(kv)+abs(lam)*np.linalg.norm(mv)+1e-300)))
    return dict(lambda_values=vals.tolist(),nodes=nodes,residuals=res,mesh=mesh,quadrature=quadrature,
                basis="continuous P2 y=zeta/x^3",background_identity=problem.background.identity,
                surface_graded=surface_graded,sampled_nodes_only=True,background_samples=mesh*quadrature)


class HighOvertoneRadialProblem(RadialProblem):
    """Phase roots with P2 comparison on the public H8 run's P1 sample budget."""

    def matrix(self, mesh, n_max):
        if mesh // 2 < max(12, n_max + 3):
            return super().matrix(mesh, n_max)
        spectrum = p2_spectrum(self, mesh // 2, n_max, surface_graded=n_max>8)
        return spectrum["lambda_values"], spectrum["nodes"], spectrum["residuals"]

    def solve_radial(self, omega2_interval, n_max, **kw):
        modes = super().solve_radial(omega2_interval, n_max, **kw)
        mesh = kw.get("mesh", 128)
        p2 = mesh // 2 >= max(12, n_max + 3)
        for mode in modes:
            mode.residuals.update(matrix_basis="P2" if p2 else "P1",
                                  matrix_elements=mesh // 2 if p2 else mesh,
                                  matrix_quadrature=8 if p2 else 4,
                                  matrix_surface_graded=p2 and n_max>8)
        return modes
