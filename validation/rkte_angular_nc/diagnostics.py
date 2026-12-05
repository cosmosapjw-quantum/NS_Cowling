"""Fixed-snapshot mode, rheology, and optical analyses, no new inference."""
from pathlib import Path
import json, numpy as np
from scipy.optimize import linprog
from numpy.polynomial.legendre import leggauss
from compose_eos.rkte_nc_angular import angular_generator
def material():
    d=json.load(open('gfz_fs1.json'));omega,gp,gpp=np.array(d['data']).T;etas=d['eta'];delta=.02
    def deficit(x,y):return y-x*x-y*y
    lows=np.min([deficit(gp*a/(omega*eta),gpp*b/(omega*eta)) for a in [1-delta,1+delta] for b in [1-delta,1+delta] for eta in etas],axis=0)
    nominal=deficit(gp/(omega*np.mean(etas)),gpp/(omega*np.mean(etas)))
    # One Maxwell mode + arbitrary Newtonian solvent: omega^2/G' affine.
    # Prove infeasibility with a triple: interior interval misses the chord.
    s=omega**2;f=s/gp;idx=np.argsort(s);s=s[idx];f=f[idx]
    checks=[]
    for i in range(len(s)):
      for j in range(i+1,len(s)):
       for k in range(j+1,len(s)):
        a=(s[k]-s[j])/(s[k]-s[i]);b=1-a
        chord=a*f[i]+b*f[k]
        # f_j/(1+d)>chord/(1-d) -> rejection. Also if converse.
        crit=abs(f[j]-chord)/(f[j]+chord)
        checks.append((float(crit),int(idx[i]),int(idx[j]),int(idx[k]),float(f[j]),float(chord)))
    best=max(checks);tri=best[1:4]
    def feasible(e):
        A=np.c_[np.ones(len(s)),s/s.max()]
        y=linprog([0,0],A_ub=np.r_[A,-A],b_ub=np.r_[f/(1-e),-f/(1+e)],bounds=[(0,None),(0,None)],method='highs')
        return y.success
    lo,hi=0.,.999
    for _ in range(45):
        mid=(lo+hi)/2
        if feasible(mid):hi=mid
        else:lo=mid
    out=dict(omega=omega.tolist(),gp=gp.tolist(),gpp=gpp.tolist(),eta=etas,relative_envelope=delta,nominal_deficit=nominal.tolist(),robust_lower_deficit=lows.tolist(),max_lower_deficit=float(lows.max()),max_lower_at_omega=float(omega[lows.argmax()]),angular_span_lower_rad=float(4*np.sqrt(max(0,lows.max()))),single_Maxwell_storage_minimax_LP=float(hi),single_Maxwell_triple_lower=float(best[0]),single_Maxwell_triple_omega=[float(omega[i]) for i in tri],triple_f_j=best[4],triple_chord=best[5],feasible_2pct=feasible(delta))
    Path('material.json').write_text(json.dumps(out,indent=2));print('MATERIAL',json.dumps({k:v for k,v in out.items() if not isinstance(v,list)}),flush=True)
    return out
def modes():
    d=np.load('N32_E3_A16_O20.npz');k=np.load('angular_N32_A16.npz')
    out=[]
    for r in [0,15,31]:
        E=d['E']/d['alpha'][r];w=d['w']/d['alpha'][r];T=d['T'][r];Kc=k['Kc'][r];c=k['c']
        for l in range(5):
            a=angular_generator(Kc,c,E,w,T,l);b=angular_generator(Kc,c,E,w,T,l,True)
            va=np.linalg.eigvalsh(a);vb=np.linalg.eigvalsh(b)
            # eigenvalues can be small/near-zero: compare at a common scale.
            rnorm=np.linalg.norm(a-b,2)/max(np.linalg.norm(a,2),1e-300)
            W=w*E**2;from scipy.special import expit
            f0=expit(-E/T);s=np.sqrt(W*f0*(1-f0))
            null=np.linalg.norm(a@s)/max(np.linalg.norm(a,2)*np.linalg.norm(s),1e-300) if l==0 else None
            out.append(dict(shell=r,r_km=float(d['r'][r]),l=l,alpha=float(d['alpha'][r]),T=float(T),full=va.tolist(),matched=vb.tolist(),op_gap=float(rnorm),min_scaled=float(va[0]/max(va[-1],1e-300)),null_residual=null))
    Path('modes.json').write_text(json.dumps(out,indent=2));print('MODE_GAPS',[(a['shell'],a['l'],a['op_gap'],a['min_scaled']) for a in out],flush=True)
    return out
def bending(u,y,N=96):
    """Exact primary outward Schwarzschild ray; y=b/bmax; R>3GM/c^2."""
    x,w=leggauss(N);t=(x+1)/2;z=1-t*t
    b=np.asarray(y)/np.sqrt(1-u)
    return b[...,None].__mul__(2*t/np.sqrt(np.maximum(1-b[...,None]**2*z*z*(1-u*z),1e-300)))@(w/2)
def pulse(M,R,Nb,Nphi,inc=60,spot=50,width=18):
    u=2*1.4766250385*M/R
    g=np.sqrt(1-u);bmax=R/g
    xx,ww=leggauss(Nb);y=np.sqrt((xx+1)/2);psi=bending(u,y);phi=(np.arange(Nphi)+.5)*2*np.pi/Nphi
    inc,spot,width=np.deg2rad([inc,spot,width]);phase=np.linspace(0,2*np.pi,96,endpoint=False)
    nx=np.sin(psi)[:,None]*np.cos(phi)[None,:];ny=np.sin(psi)[:,None]*np.sin(phi)[None,:];nz=np.cos(psi)[:,None]
    # Observer coordinate system: fixed spin axis (sin i,0,cos i).
    S=np.array([np.sin(inc),0,np.cos(inc)]);a=np.array([-np.cos(inc),0,np.sin(inc)]);b=np.array([0,1,0])
    normals=np.cos(spot)*S[:,None]+np.sin(spot)*(a[:,None]*np.cos(phase)+b[:,None]*np.sin(phase))
    out=[]
    for v in normals.T:
        cs=np.clip(v[0]*nx+v[1]*ny+v[2]*nz,-1,1)
        I=.05+np.exp(-(1-cs)/width**2)
        out.append(np.pi*bmax*bmax*g**4*np.dot(ww/2,I.mean(1)))
    return phase,np.array(out),u,bmax
def optics():
    a=json.load(open('stellar_results.json'));stars=[x['star'] for x in a if x['N']==129];out=[]
    for q in stars:
        M,R=q['M'],q['R'];phase,f,u,b=pulse(M,R,64,128);_,fine,_,_=pulse(M,R,128,256)
        flaterr=np.max(abs(bending(0,np.linspace(0,.999,30))-np.arcsin(np.linspace(0,.999,30))))
        out.append(dict(M=M,R=R,u=u,bmax=b,phase=phase.tolist(),pulse=fine.tolist(),normalized=(fine/fine.mean()).tolist(),refine=float(max(abs(f-fine))/max(fine)),flaterr=float(flaterr),pulsed_fraction=float((fine.max()-fine.min())/(fine.max()+fine.min()))))
    normdiff=max(abs(np.array(out[0]['normalized'])-out[1]['normalized']))
    # Geometry sensitivity, fixed emission model; not observed signal.
    result=dict(stars=out,normalized_max_difference=float(normdiff),assumptions='static Schwarzschild, smooth single Gaussian spot, isotropic bolometric I, 60 deg inclination, 50 deg colatitude, 18 deg width, 5 percent background; no Doppler, time delay, atmosphere, detector or likelihood')
    Path('optics.json').write_text(json.dumps(result,indent=2));print('OPTICS',[(x['M'],x['R'],x['refine'],x['flaterr'],x['pulsed_fraction']) for x in out],normdiff,flush=True);return result
if __name__=='__main__':material();modes();optics()
