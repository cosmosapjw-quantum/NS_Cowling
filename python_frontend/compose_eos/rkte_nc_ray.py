"""Independent spherical ray-volume formal solution for isotropic NC.
Exact segment exponentials, piecewise constant material and path metric.
Collisions use self-consistent volume/angle averaged f in each shell.
Not the matched-first-moment angular closure of the finite-volume solver.
"""
import numpy as np
from .rkte_multilepton import gauss
from .rkte_spectral_urca import phase_density,CK

def geometry(A,V,alpha,order=6):
    # b^2 = A_upper - t^2 resolves grazing-ray square-root end point.
    x,w=gauss(order);a=np.asarray(A);d=np.sqrt(np.diff(a))
    t=d[:,None]*(1+x)/2;bb=(a[1:,None]-t*t).ravel();ww=(w*d[:,None]*t).ravel()
    s=np.sqrt(np.maximum(a[:,None]-bb[None,:],0.))
    geom=3*V*alpha/np.diff(a**1.5)
    length=np.diff(s,axis=0)*geom[:,None]
    vol=2*length@ww
    return length,ww,vol

def sweep(length,weight,j,chi,mean=True):
    N,ne=j.shape;nr=len(weight);k=j+chi;eq=np.divide(j,k,out=np.zeros_like(k),where=k>0)
    t=length[:,:,None]/CK*k[:,None,:]
    a=-np.expm1(-t)
    h=np.empty_like(t);small=t<1e-3
    z=t[small];h[small]=z*(.5-z*(1/6-z*(1/24-z*(1/120-z/720))))
    z=t[~small];h[~small]=1-a[~small]/z
    f=np.zeros((nr,ne));total=np.zeros((N,ne));net=np.zeros_like(total)
    lw=length*weight[None,:]
    for direction in [range(N-1,-1,-1),range(N)]:
      for r in direction:
        delta=eq[r][None,:]-f
        total[r]+=lw[r]@(f+delta*h[r])
        jump=delta*a[r]
        net[r]+=weight@jump
        f=f+jump
    return total/(2*lw.sum(1)[:,None]),weight@f,net

def solve_ray(A,V,alpha,E,w,j,chi,K,order=6,tol=2e-13,maxit=1600):
    N,ne=j.shape;L,bw,vol=geometry(A,V,alpha,order);W=w*phase_density(E)
    G=K.transpose(0,2,1)*W[None,None,:]/W[None,:,None]
    def source(J):
        J=J[:,:,None]
        return j+(G@J)[:,:,0],chi+(K@(1-J))[:,:,0]
    J,F,net=sweep(L,bw,j,chi);hist=[]
    for it in range(maxit):
        jj,xx=source(J);Y,F,net=sweep(L,bw,jj,xx)
        err=float(np.max(abs(Y-J)));hist.append(err)
        if err<tol:break
        J=Y
    if err>=tol:raise ValueError(('ray lambda iteration failed',it,err))
    # Evaluate exact integrated collision terms using the converged cell mean,
    # not by differentiating a boundary-flux fit.
    J=Y;fac=np.pi*1e54*vol[:,None]*W[None,:]
    cc=fac*(j*(1-J)-chi*J)
    GJ=(G@J[:,:,None])[:,:,0];KJ=(K@(1-J)[:,:,None])[:,:,0]
    sc=fac*((1-J)*GJ-J*KJ)
    flux=np.pi*1e54*CK*W*F
    ef=float(E@flux);nf=float(sum(flux))
    out=dict(iterations=it,residual=err,volume_relative=float(max(abs(vol/(4*V*alpha)-1))),energy=ef,number=nf,cc_energy=float(np.sum(cc*E)),nc_energy=float(np.sum(sc*E)),cc_number=float(cc.sum()),nc_shell_number_relative=float(np.max(abs(sc.sum(1))/np.maximum(np.sum(abs(sc),1),1e-300))),energy_balance_relative=float(abs(ef-np.sum((cc+sc)*E))/max(abs(ef),1e-300)),number_balance_relative=float(abs(nf-np.sum(cc+sc))/max(abs(nf),1e-300)),telescoping=float(np.linalg.norm(net.sum(0)-F)/max(np.linalg.norm(F),1e-300)),min_f=float(J.min()),max_f=float(J.max()),history=hist)
    return J,flux,cc,sc,out
