import numpy as np,json
from pathlib import Path
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from compose_eos.rkte_collision_cell import *
from compose_eos.rkte_spectral_urca import spectral,nodes,phase_density,mobility
from transport_campaign import M,state,core_interp
def hessian(n,T,y):
    q=M.matter(n,T,*y);ht=2e-3;hy=1e-5
    def partial(hscale):
        a=M.matter(n,T+ht*hscale,*y);b=M.matter(n,T-ht*hscale,*y)
        st=(a['s']-b['s'])/(2*ht*hscale);ft=np.array([(a[k]-b[k])/(2*ht*hscale) for k in ['mu_e','mu_mu']])
        cols=[];sy=[]
        for i in range(2):
            d=np.eye(2)[i]*hy*hscale;u=M.matter(n,T,*(y+d));v=M.matter(n,T,*(y-d))
            cols.append([(u[k]-v[k])/(2*hy*hscale) for k in ['mu_e','mu_mu']]);sy.append((u['s']-v['s'])/(2*hy*hscale))
        Ht=np.array(cols).T;A=1/st;H=np.block([[np.array([[A]]),(A*ft)[None,:]],[(A*ft)[:,None],Ht+A*np.outer(ft,ft)]])
        return (H+H.T)/2,Ht,ft,np.array(sy),st
    H,Ht,ft,sy,st=partial(1.);H2,*_=partial(.5)
    # Independent entropy-coordinate finite differences of the conjugate vector.
    s=q['s'];h=1e-5;out=[]
    def conj(u):
        T0=brentq(lambda z:M.matter(n,z,*u[1:])['s']-u[0],max(.1,T-.4),min(4.95,T+.4),xtol=1e-11)
        m=M.matter(n,T0,*u[1:]);return np.array([T0,m['mu_e'],m['mu_mu']])
    x=np.r_[s,y]
    for i in range(3):
        v=h*np.eye(3)[i];out.append((conj(x+v)-conj(x-v))/(2*h))
    ref=np.array(out).T
    return H,Ht,dict(maxwell=float(max(abs(sy+ft))),halving=float(np.linalg.norm(H-H2)/np.linalg.norm(H2)),entropy_coordinate_rel=float(np.linalg.norm(H-ref)/np.linalg.norm(ref)),min_H=float(eigh(H,eigvals_only=True)[0]),H=H.tolist(),Ht=Ht.tolist(),dTds=float(1/st))
def main():
    rc,it,calc=core_interp('npemu_129');rr=[.05*rc,.65*rc];out=[]
    for r in rr:
        mass,n,nu,p,T,Yp,Ye,Ymu=[z[0] for z in calc(np.array([r]))]
        z=M.isentrope(n,.08,True);T=z['T'];y=np.array([z['Ye'],z['Ymu']]);H,Ht,h=hessian(n,T,y)
        E,w=nodes(np.array([0.,.5,1.,2.,3.,4.,6.,8.,12.,16.,24.,32.])*T,4)
        J=[];C=[];Es=[];a=[];fl=[];sg=[];err=0.
        for i,(m,mu,aff) in enumerate(state(n,T,*y,True)):
            for sign in [1,-1]:
                zz=np.array([spectral(T,m,mu,aff,e,sign,4,48.,True) for e in E]);err=max(err,max(zz[:,2]))
                # Use exact beta root affinity rounded to zero for the equilibrium linearisation.
                J.extend(zz[:,0]);C.extend(zz[:,0]*np.exp(E/T));Es.extend(E);a.extend(w*phase_density(E)/n);fl.extend([i]*len(E));sg.extend([sign]*len(E))
        Es,a,J,C,fl,sg=map(np.array,(Es,a,J,C,fl,sg));fl=fl.astype(int)
        G,B,c,Q,Qi,den=gram_generator(T,H,Es,a,fl,sg,J,C)
        null=np.linalg.norm(c@B)/(max(np.linalg.norm(c)*np.linalg.norm(B),1e-300))
        vals=eigh(G,eigvals_only=True)
        # Arbitrary, bounded non-equilibrium occupations, actual coefficient ratios;
        # exact entropy balance uses mu=0 at the beta point.
        f=expit(-Es/T)*(.3+.4*np.cos(Es/T)**2)
        b=balances(T,np.zeros(2),Es,a,fl,sg,J,C,f)
        # independently solve linear cell with conserved covectors; choose modest
        # whitened amplitude and zero initial radiation perturbation.
        v0=np.r_[Q@np.array([0.,1e-4,-5e-5]),np.zeros(len(Es))]
        ev,U=eigh(G);proj=U.T@v0
        t=np.r_[0.,np.geomspace(1e-7,.1,80)]
        arr=(np.exp(-t[:,None]*np.maximum(ev,0))*proj)@U.T
        c0=c@v0;cons=float(np.max(np.abs(arr@c.T-c0))/max(np.linalg.norm(c0),1e-300))
        e0=v0@v0;en=np.sum(arr**2,axis=1)/e0
        freqs=np.geomspace(1,1e7,70);mob=[]
        for kappa in [0.,1e3,1e5]:
            GG,*_=gram_generator(T,H,Es,a,fl,sg,J,C,kappa)
            arr0=[]
            for freq in freqs:
                z0=effective_matter(GG,2*np.pi*freq)
                arr0.append([float(np.linalg.norm(z0,2)/max(np.linalg.norm(GG[:3,:3],2),1e-300)),float(eigh((z0+z0.conj().T)/2,eigvals_only=True)[0])])
            mob.append(dict(escape=kappa,curve=arr0))
        res=dict(r=float(r),n=float(n),T=T,Ye=float(y[0]),Ymu=float(y[1]),hessian=h,reciprocity=float(err),conservation_column_relative=float(null),eigen_min=float(vals[0]),eigen_max=float(vals[-1]),zero_abs_sorted=np.sort(abs(vals))[:6].tolist(),cell_conservation_relative=cons,energy_final=float(en[-1]),entropy_production=float(b['entropy']),entropy_res=float(abs(b['entropy']-b['entropy_from_rates'])/max(abs(b['entropy']),1e-300)),energy_res=b['energy_res'],lepton_res=b['lepton_res'].tolist(),frequency=freqs.tolist(),memory=mob,time=t.tolist(),energy=en.tolist(),final_matter=(Qi@arr[-1,:3]).tolist(),max_rates=[float(max(J+C)),float(np.min(J+C))])
        out.append(res);Path('cell_results.json').write_text(json.dumps(out,indent=2));print('CELL',json.dumps({k:v for k,v in res.items() if k not in ['frequency','memory','time','energy']}),flush=True)
        np.savez_compressed(f'cell_{len(out)}.npz',H=H,Es=Es,a=a,J=J,C=C,flavor=fl,sign=sg,G=G,conservation=c,t=t,states=arr)
if __name__=='__main__':main()
