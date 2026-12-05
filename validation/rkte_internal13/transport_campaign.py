"""Scoped DU-only static GR spherical emission/absorption transport.
No NC scattering in transfer solution (separate diagnostic), MU or exterior
opacity. beta-equilibrium matter held fixed; no claim of a cooling trajectory.
"""
import json,numpy as np,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scipy.interpolate import PchipInterpolator,RegularGridInterpolator
from scipy.optimize import brentq
from scipy.integrate import simpson
from compose_eos.rkte_multilepton import *
from compose_eos.rkte_spectral_urca import *
from compose_eos.rkte_urca_full import rates
from compose_eos.rkte_neutrino_kinetics import muf,transport
from compose_eos.rkte_lagrangian_star import MSKM,CONV
R=json.load(open('beta_slices.json'));A=np.load('sfho_slices.npy');M=BaryonFit(R,A)
v=np.load('micro_slice.npy');tt=np.unique(v[:,0]);nn=np.unique(v[:,1]);yy=np.unique(v[:,2]);v=v[np.lexsort((v[:,2],v[:,1],v[:,0]))]
MI=RegularGridInterpolator((tt,np.log(nn),yy),v[:,3:].reshape(len(tt),len(nn),len(yy),2))
def state(n,T,Ye,Ymu,with_mu):
    yp=Ye+Ymu
    mass=MI([T,np.log(n),yp]).ravel()
    mn=muf(n*(1-yp),mass[0],T);mp=muf(n*yp,mass[1],T)
    if with_mu:
        q=M.matter(n,T,Ye,Ymu)
        ls=[(1e-12,q['mue'],-q['mu_e']),(MMU,q['mumu'],-q['mu_mu'])]
    else:
        me=electron(n,Ye,T)[0];ls=[(1e-12,me,-(M.baryon(n,T,Ye)[3]+me))]
    return [(np.r_[mass,m],np.array([mn,mp,mu]),aff) for m,mu,aff in ls]
def job(a):
    n,T,Ye,Ymu,nu,Es,O,wm=a;ls=state(n,T,Ye,Ymu,wm);out=[]
    for masses,mus,aff in ls:
        for sign in [1,-1]:
            out.append([spectral(T,masses,mus,aff,E*np.exp(-nu),sign,O,48.)[:2] for E in Es])
    return np.array(out).transpose(1,0,2)
def core_interp(tag):
    z=np.load(tag+'.npz');p=z['profile'];q=z['core'];r=p[:,1];ok=np.r_[True,np.diff(r)>0];r=r[ok];p=p[ok];r[0]=0.
    it=PchipInterpolator(r,p[:,[2,3,8,9]],axis=0)
    rc=brentq(lambda r:it(r)[1]-.22,r[0],r[-1])
    leps=PchipInterpolator(np.log(q[:,0]),q[:,1:5],axis=0)
    def calc(r):
        mass,n,nu,p=it(r).T;T,Yp,Ye,Ymu=leps(np.log(n)).T
        return mass,n,nu,p,T,Yp,Ye,Ymu
    return rc,it,calc
def run(tag,N,O,EO,pool,cluster=False,tail=False):
    wm=tag.startswith('npemu');rc,it,calc=core_interp(tag);u=np.linspace(0,1,N+1);edges=rc*(1-(1-u)**2) if cluster else rc*u;r=(edges[1:]+edges[:-1])/2
    mass,n,nu,p,T,Yp,Ye,Ymu=calc(r);B=1-2*mass*MSKM/r
    g=(mass*MSKM+4*np.pi*r**3*p*CONV)/(r*r*B)
    xx=edges*np.exp(-it(edges)[:,2])
    if np.any(np.diff(xx)<=0):raise ValueError("turning map not monotone")
    geom=np.exp(nu)/(1-r*g)/np.sqrt(B)
    # use actual shell redshift and phase-space spectra; finite E window declared
    tr=float(max(T*np.exp(nu)));Es,ws=nodes(np.array([0.,.5,1.,2.,3.,4.,6.,8.,12.,16.,24.,32.]+([40.,48.] if tail else []))*tr,EO)
    tab=np.array(list(pool.map(job,[(a,b,c,d,e,Es,O,wm) for a,b,c,d,e in zip(n,T,Ye,Ymu,nu)])))
    j=tab[:,:,:,0];chi=tab[:,:,:,1]
    b2,w=nodes(xx**2,4);escape=np.zeros_like(j[0]);net=np.zeros_like(j);thin=np.zeros_like(escape)
    for a,weight in zip(b2,w):
        y,z=ray_shells(xx,geom,j,chi,a);escape+=weight*y;net+=weight*z
        ds=np.diff(np.sqrt(np.maximum(xx**2-a,0.)))*geom
        thin+=weight*2*np.einsum('i,ijk->jk',ds,j)/CK
    # Number luminosity spectral coefficient at infinity per MeV (1 km=1e18 fm).
    factor=np.pi*CK*1e54*phase_density(Es)[:,None]
    F=escape*factor;Ft=thin*factor;Nlocal=net*factor[None,:,:]
    nspec=np.sum(F*ws[:,None],axis=0);qspec=np.sum(F*(Es*ws)[:,None],axis=0)
    nt=np.sum(Ft*ws[:,None],axis=0);qt=np.sum(Ft*(Es*ws)[:,None],axis=0)
    vol=4*np.pi*r*r*np.diff(edges)/np.sqrt(B)*1e54
    Vthin=np.einsum('i,ij,ijk,j->k',vol,phase_density(Es[None,:]*np.exp(-nu[:,None])),j,Es*ws)
    # center-to-core optical depth in same approximation; no scattering here
    tau=np.einsum('i,ijk->jk',np.diff(edges)/np.sqrt(B),(j+chi)/CK)
    eq=np.divide(j,j+chi,out=np.zeros_like(j),where=j+chi>0);expected=expit(-(Es[None,:,None]*np.exp(-nu[:,None,None]))/T[:,None,None])
    # actual table state is beta equilibrium to spline error, so compare with stated tolerance
    valid=(j+chi)>0;eqerr=float(np.max(abs(eq[valid]-np.broadcast_to(expected,eq.shape)[valid])))
    rec=dict(tag=tag,N=N,order=O,Eorder=EO,cluster=cluster,tail=tail,rc=float(rc),Tr=tr,number=nspec.tolist(),energy=qspec.tolist(),thin_energy=qt.tolist(),volume_thin_energy=Vthin.tolist(),thin_volume_relative=float(np.linalg.norm(qt-Vthin)/np.linalg.norm(Vthin)),telescoping_relative=float(np.linalg.norm(np.sum(Nlocal,axis=0)-F)/np.linalg.norm(F)),eq_abs_error=eqerr,tau_at_3T=tau[np.argmin(abs(Es-3.151*tr))].tolist(),energy_at_3T=float(Es[np.argmin(abs(Es-3.151*tr))]),escape_fraction=float(sum(qspec)/sum(qt)),profile=[[float(a),float(b),float(c),float(d),float(e),float(f)] for a,b,c,d,e,f in zip(r,n,T,Ye,Ymu,nu)])
    name=f'{tag}_N{N}_O{O}_E{EO}'+("_cluster" if cluster else "")+("_tail" if tail else "");np.savez_compressed(name+'.npz',r=r,edges=edges,energy=Es,weights=ws,j=j,chi=chi,F=F,Fthin=Ft,tau=tau,net=Nlocal,T=T,n=n,Ye=Ye,Ymu=Ymu,nu=nu)
    print('TRANSPORT',json.dumps({k:v for k,v in rec.items() if k!='profile'}),flush=True)
    return rec

def independent(tag):
    rc,it,calc=core_interp(tag);mass,n,nu,p,T,Yp,Ye,Ymu=calc(np.array([rc*.05,rc*.55,rc*.88]))
    out=[]
    for i in range(3):
        ls=state(n[i],T[i],Ye[i],Ymu[i],True)
        for l,(m,mu,aff) in enumerate(ls):
            E,w=nodes(np.array([0.,.5,1.,2.,3.,4.,6.,8.,12.,16.,24.,32.])*T[i],5)
            val=[];err=0.
            for s in [1,-1]:
                z=np.array([spectral(T[i],m,mu,aff,e,s,6,48.,True) for e in E]);err=max(err,float(max(z[:,2])));val.append([float(np.dot(w,phase_density(E)*z[:,0])),float(np.dot(w,E*phase_density(E)*z[:,0]))])
            ref=rates(T[i],m,mu,aff,order=6,cutoff=48.)
            calc1=np.array([val[0][0],val[1][0],val[0][1]+val[1][1]])
            out.append(dict(r=float([rc*.05,rc*.55,rc*.88][i]),n=float(n[i]),T=float(T[i]),lepton=l,ref=ref.tolist(),spectral=calc1.tolist(),relative_norm=float(np.linalg.norm(calc1-ref)/max(np.linalg.norm(ref),1e-100)),reciprocity=err))
    Path('spectral_checks.json').write_text(json.dumps(out,indent=2));print('CHECKS',json.dumps(out),flush=True)
def main():
    out=[]
    with ProcessPoolExecutor(max_workers=8) as pool:
        for tag,N,O,EO in [('npemu_129',8,3,3),('npemu_129',16,4,4),('npe_129',16,4,4)]:
            r=run(tag,N,O,EO,pool);out.append(r);Path('transport_results.json').write_text(json.dumps(out,indent=2))
    independent('npemu_129')
if __name__=='__main__':main()
