"""Phase-fitted variational reference. No LayeredRadial transfer or block call."""
import math
import numpy as np
from scipy.linalg import eigh

from compose_modes.operators import C_KM


def solve(b, laws, cells, quadrature=6):
    R=b.radius_km
    center=b.state_at_radius(0.)
    Hc=center.epsilon+center.pressure
    contacts=[b.state_at_enthalpy(h,side="high") for h in b.crossings]
    edges=[0.] + [q.r_km/R for q in contacts] + [1.]
    # The unknown is v with zeta=x^3 v. Only rapid interfaces split the node.
    phases=[]
    offset=0
    for seg in range(3):
        idx=np.arange(2*cells+1)+offset
        phases.append(idx)
        offset=int(idx[-1])+(1 if seg<2 and laws[seg]=="rapid" else 0)
    size=int(phases[-1][-1])+1
    K=np.zeros((size,size)); M=np.zeros_like(K)
    tg,wg=np.polynomial.legendre.leggauss(quadrature)
    for (lo,hi),idx in zip(zip(edges,edges[1:]),phases):
        dx=(hi-lo)/cells
        for i in range(cells):
            nodes=idx[2*i:2*i+3]
            ix=np.ix_(nodes,nodes)
            for t,weight in zip((tg+1)/2,wg/2):
                x=lo+(i+t)*dx
                q=b.state_at_radius(float(x*R))
                H=(q.epsilon+q.pressure)/Hc
                P=H*q.chi_eq*math.exp(q.Lambda+3*q.Phi)/x**2
                Q=H*math.exp(q.Lambda+3*q.Phi)*(R*q.dPhi_dr*(R*q.dPhi_dr+4/x)
                       -8*math.pi*R**2*q.pressure*math.exp(2*q.Lambda))/x**2
                W=H*math.exp(3*q.Lambda+q.Phi)/x**2
                N=np.array([2*t*t-3*t+1,4*t*(1-t),2*t*t-t])
                Np=np.array([4*t-3,4-8*t,4*t-1])/dx
                z=x**3*N; zp=3*x*x*N+x**3*Np
                K[ix]+=dx*weight*(P*np.outer(zp,zp)-Q*np.outer(z,z))
                M[ix]+=dx*weight*W*np.outer(z,z)
    for j,law in enumerate(laws):
        if law=="rapid":
            qi=contacts[j]; qo=b.state_at_enthalpy(b.crossings[j],side="low")
            x=edges[j+1]
            J=-x*x*math.exp(-3*qi.Phi-qi.Lambda)*Hc/R*(1/qo.dP_dr-1/qi.dP_dr)
            assert J>0
            ids=[phases[j][-1],phases[j+1][0]]
            K[np.ix_(ids,ids)]+=x**6*np.array([[1.,-1.],[-1.,1.]])/J
    scale=1/np.sqrt(np.diag(M))
    vals,vec=eigh(K*scale[:,None]*scale[None,:],M*scale[:,None]*scale[None,:],subset_by_index=(0,1))
    alt=eigh(K*scale[:,None]*scale[None,:],M*scale[:,None]*scale[None,:],driver="gvd",eigvals_only=True)[0]
    alt_hz=float(math.sqrt(alt)*C_KM/(2*math.pi*R))
    v=vec[:,0]*scale
    if v[0]<0:v*=-1
    profile=[]
    for j,idx in enumerate(phases):
        nodes=np.linspace(edges[j],edges[j+1],len(idx))
        # Compare physical radial displacements in every phase, one-sided at jumps.
        samples=np.linspace(edges[j],edges[j+1],17)
        for n,x in enumerate(samples):
            q=b.state_at_enthalpy(b.crossings[j-1],side="low") if j>0 and n==0 else (
                b.state_at_enthalpy(b.crossings[j],side="high") if j<2 and n==16 else
                b.state_at_radius(float(x*R),side="interior" if x==1. else None))
            u=x*math.exp(q.Phi)*np.interp(x,nodes,v[idx])
            profile.append(float(u))
    profile=np.asarray(profile);profile/=np.max(abs(profile))
    return dict(lambda_values=vals.tolist(),frequencies_Hz=(np.sqrt(vals)*C_KM/(2*math.pi*R)).tolist(),
                profile=profile.tolist(),alternate_driver_f0_Hz=alt_hz,cells_per_phase=cells,quadrature=quadrature)
