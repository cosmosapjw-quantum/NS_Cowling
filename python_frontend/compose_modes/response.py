"""G15 scoped time-domain response. Dimensionless T=ct/Mgeom and s=r*/Mgeom.
A finite causal truncation is not an outgoing frequency-domain condition.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.linalg import svd
from scipy.optimize import least_squares

class ResponseError(ValueError):pass
def need(ok,msg):
    if not ok:raise ResponseError(msg)

def bump(x,center,width,power=6):
    """Compact C^(power-1) real initial pulse and exact two derivatives."""
    x=np.asarray(x,float);z=(x-center)/width
    need(width>0 and type(power) is int and power>=4,"smooth compact pulse")
    m=abs(z)<1;u=np.zeros_like(x);du=u.copy();ddu=u.copy()
    q=z[m];a=1-q*q
    u[m]=a**power;du[m]=-2*power*q*a**(power-1)/width
    ddu[m]=(-2*power*a**(power-1)+4*power*(power-1)*q*q*a**(power-2))/width**2
    return u,du,ddu

@dataclass(frozen=True)
class InitialData:
    metric:np.ndarray
    velocity:np.ndarray
    constraint_solution:dict
    fluid:np.ndarray|None=None

@dataclass(frozen=True)
class WaveProblem:
    s:np.ndarray
    potential:np.ndarray
    kind:str="axial"
    metadata:dict|None=None
    def __post_init__(self):
        s=np.array(self.s,float,copy=True);V=np.array(self.potential,float,copy=True)
        need(s.ndim==1 and len(s)>=16 and V.shape==s.shape and np.isfinite(s).all() and np.isfinite(V).all(),"finite grid/potential")
        h=np.diff(s)
        need(h[0]>0 and np.max(abs(h-h[0]))<1e-9*h[0],"uniform increasing tortoise grid")
        need(np.all(V>=0),"positive scalar energy scope")
        s.flags.writeable=False;V.flags.writeable=False
        object.__setattr__(self,"s",s);object.__setattr__(self,"potential",V)

def causal_limit(outer,source_right,extraction):
    """Earliest outer reflection of compact initial support (unit speed)."""
    need(source_right<outer and extraction<outer,"finite domain")
    return float(2*outer-source_right-extraction)

def energy_half(a,b,V,h,dt):
    """Exact invariant of real leapfrog with homogeneous Dirichlet ends."""
    return float(.5*h*(np.dot((b-a)/dt,(b-a)/dt)+np.dot(np.diff(a),np.diff(b))/h**2+np.dot(V*a,b)))

def evolve_linear(problem,initial,time_window,*,boundary="causal_dirichlet",
                 courant=.35,radii=(),sample_stride=1,max_evaluations=200000,
                 monitor=None,monitor_stride=64):
    """Second-order centered scalar wave IVP. Whole semidiscrete operator
    applications and gridpoint updates counted separately. No spectral input.
    """
    s=problem.s;V=problem.potential;h=s[1]-s[0]
    need(0<courant<=.5 and courant**2*(4+h*h*np.max(V))<4,"CFL bound")
    need(boundary in ("causal_dirichlet","sommerfeld"),"boundary")
    need(math.isfinite(time_window) and time_window>0 and type(sample_stride) is int and sample_stride>=1,"time controls")
    a=np.asarray(initial.metric,float).copy();v=np.asarray(initial.velocity,float).copy()
    need(a.shape==v.shape==s.shape and np.isfinite(a).all() and np.isfinite(v).all(),"constraint initial shape")
    need(max(abs(a[0]),abs(a[-1]),abs(v[0]),abs(v[-1]))<1e-14*max(1.,np.max(abs(a)),np.max(abs(v))),"constraint regular/compact boundary")
    need(initial.fluid is None,"scalar axial radiative sector has no fluid-led data")
    support=np.flatnonzero((a!=0)|(v!=0))
    sr=float(s[support[-1]]) if len(support) else float(s[0])
    # Metadata support bound may be conservative by less than one grid cell.
    if "support_right" in initial.constraint_solution:
        bound=float(initial.constraint_solution["support_right"])
        need(sr<=bound+1e-10*h and bound<s[-1],"constraint support identity");sr=bound
    elif len(support):sr=min(float(s[-1]-h),sr+h)
    dt=courant*h;n=int(math.ceil(time_window/dt));need(n+1<=max_evaluations,"RESOURCE_LIMIT")
    rr=np.asarray(radii,float);need(rr.ndim==1 and len(rr)>0 and np.all((rr>s[0])&(rr<s[-1])),"extraction coordinates")
    ix=np.floor((rr-s[0])/h).astype(int);frac=(rr-s[ix])/h
    def extract(u):return (1-frac)*u[ix]+frac*u[ix+1]
    def rhs(u):return (u[2:]-2*u[1:-1]+u[:-2])/h**2-V[1:-1]*u[1:-1]
    def boundary_at(new,old):
        new[0]=0
        new[-1]=0 if boundary=="causal_dirichlet" else old[-2]+(courant-1)/(courant+1)*(new[-2]-old[-1])
    b=a+dt*v;b[1:-1]+=.5*dt**2*rhs(a);boundary_at(b,a)
    times=[0.];waves=[extract(a)];energy0=energy_half(a,b,V,h,dt)
    energies=[energy0];monitor_rows=[];previous=a;now=b
    for j in range(1,n+1):
        new=np.empty_like(now);new[1:-1]=2*now[1:-1]-previous[1:-1]+dt**2*rhs(now)
        boundary_at(new,now)
        if j%sample_stride==0:
            times.append(j*dt);waves.append(extract(now))
        if j%monitor_stride==0 or j==1 or j==n:
            need(np.isfinite(new).all(),"RESPONSE_UNRESOLVED nonfinite evolution")
            energies.append(energy_half(now,new,V,h,dt))
            if monitor:monitor_rows.append(monitor(j*dt,previous,now,new,dt))
        previous,now=now,new
    return dict(t=np.asarray(times),waveform=np.asarray(waves),radii=rr,dt=dt,h=h,
        support_right=sr,causal_limit=[causal_limit(s[-1],sr,x) for x in rr],
        boundary=boundary,energy0=energy0,energy_final=energies[-1],
        energy_relative_drift=max(abs(e-energy0) for e in energies)/max(abs(energy0),1e-300),
        monitor=monitor_rows,operator_evaluations=n+1,point_updates=(n+1)*(len(s)-2),
        grid_points=len(s),time_end=times[-1],scope="finite reduced scalar wave; no full polar/stratified/interface IVP")

def extract_waveform(evolution,radius):
    i=np.where(np.isclose(evolution["radii"],radius,rtol=0,atol=1e-12))[0]
    need(len(i)==1,"extraction not recorded")
    return evolution["t"].copy(),evolution["waveform"][:,i[0]].copy()

def _fit(t,y,order,max_omega):
    """Blind real-signal matrix pencil, followed by variable projection.
    k=omega M/c with exp(-ikT). No supplied target poles.
    """
    dt=t[1]-t[0];span=t[-1]-t[0]
    # Fixed cap on Hankel dimension. Decimate only within declared Nyquist.
    stride=max(1,len(t)//180)
    stride=min(stride,max(1,int(.7*math.pi/(max_omega*dt))))
    tt=t[::stride]-t[0]; yy=y[::stride];ds=dt*stride
    m=len(yy)//2;r=2*order
    if m<=r+2:return dict(status="RESPONSE_UNRESOLVED",reason="short window")
    H=np.lib.stride_tricks.sliding_window_view(yy,m+1)
    U,S,Vh=svd(H[:,:-1],full_matrices=False)
    if S[r-1]<1e-11*S[0]:return dict(status="RESPONSE_UNRESOLVED",reason="rank deficient model order")
    B=(U[:,:r].conj().T@H[:,1:]@Vh[:r].conj().T)/S[:r][None,:]
    poles=np.linalg.eigvals(B)
    good=[complex(np.angle(z)/ds,math.log(abs(z))/ds) for z in poles if abs(z)>0 and np.angle(z)>1e-8]
    if len(good)!=order:return dict(status="RESPONSE_UNRESOLVED",reason="nonoscillatory pencil")
    good=sorted(good,key=lambda z:z.real)
    if any(z.real>=max_omega or z.imag>0.05 or z.real*span<1.5*math.pi for z in good):
        return dict(status="RESPONSE_UNRESOLVED",reason="unresolved cycles or pencil range",pencil=good)
    scale=max(np.max(abs(y)),1e-300);yn=y/scale;time=t-t[0]
    def project(params,detail=False):
        X=np.column_stack([f for a,b in zip(params[::2],params[1::2]) for f in (np.exp(b*time)*np.cos(a*time),np.exp(b*time)*np.sin(a*time))])
        coeff=np.linalg.lstsq(X,yn,rcond=1e-12)[0];res=X@coeff-yn
        return (res,coeff) if detail else res
    lo=np.tile([max(.1/span,1e-8),-max_omega],order)
    hi=np.tile([max_omega,0.],order)
    x0=np.clip(np.array([[z.real,z.imag] for z in good]).reshape(-1),lo+1e-12,hi-1e-12)
    opt=least_squares(project,x0,bounds=(lo,hi),max_nfev=60,xtol=1e-10,ftol=1e-10,gtol=1e-10)
    res,co=project(opt.x,True);k=[complex(a,b) for a,b in zip(opt.x[::2],opt.x[1::2])]
    amps=[float(scale*math.hypot(a,b)) for a,b in zip(co[::2],co[1::2])]
    rel=float(np.linalg.norm(res)/np.linalg.norm(yn))
    freq=np.fft.rfftfreq(len(res),dt)*2*math.pi
    power=abs(np.fft.rfft(res))**2
    return dict(status="RESOLVED_RINGDOWN_CANDIDATE" if opt.success and rel<.08 else "RESPONSE_UNRESOLVED",k=k[0] if order==1 else None,
        poles=k,pencil=good,amplitudes=amps,coefficients=(co*scale).tolist(),relative_residual=rel,
        residual_peak_omega=float(freq[np.argmax(power)]),residual_spectrum_peak_power=float(max(power)),
        singular_values=S[:min(8,len(S))],order=order,decimation=stride,fit_evaluations=opt.nfev,
        scope="local fit only; candidate frequency, not spectral completeness")
def fit_modes_and_tail(t,y,fit_windows,*,causal_end,max_omega=3.,order=1,noise_floor=0.):
    t=np.asarray(t,float);y=np.asarray(y,float)
    need(t.ndim==y.ndim==1 and t.shape==y.shape and len(t)>=16 and np.isfinite(t).all() and np.isfinite(y).all(),"finite waveform")
    dt=t[1]-t[0];need(dt>0 and np.max(abs(np.diff(t)-dt))<1e-7*dt,"uniform time samples")
    need(1<=order<=4 and max_omega>0 and noise_floor>=0,"bounded fit")
    rows=[]
    for lo,hi in fit_windows:
        row=dict(window=[lo,hi],causal_end=causal_end)
        if not (t[0]<=lo<hi<=t[-1]+1e-10 and hi<causal_end) or max_omega*dt>=.8*math.pi:
            row.update(status="RESPONSE_UNRESOLVED",reason="causal window or sampling alias")
        else:
            m=(t>=lo)&(t<=hi);z=y[m]
            if len(z)<16 or np.max(abs(z))<=max(5*noise_floor,1e-300):
                row.update(status="RESPONSE_UNRESOLVED",reason="unexcited/decaying noise or short window")
            else:
                row.update(_fit(t[m],z,order,max_omega))
        rows.append(row)
    return rows

def tail_fit(t,y,window,*,causal_end,noise_floor=0.):
    t=np.asarray(t,float);y=np.asarray(y,float);a,b=window;m=(t>=a)&(t<=b)
    if not (0<a<b<causal_end and b<=t[-1]) or m.sum()<16:
        return dict(status="RESPONSE_UNRESOLVED",reason="tail window causal/length")
    z=y[m];xx=t[m]
    if np.any(z*np.sign(np.median(z))<=0) or np.min(abs(z))<=5*noise_floor:
        return dict(status="RESPONSE_UNRESOLVED",reason="oscillation or noise floor in tail")
    X=np.column_stack([np.ones(len(xx)),np.log(xx)])
    co=np.linalg.lstsq(X,np.log(abs(z)),rcond=None)[0];res=np.log(abs(z))-X@co
    return dict(status="POWER_LAW_CANDIDATE",exponent=float(-co[1]),amplitude=float(np.exp(co[0])),
         log_residual_rms=float(np.sqrt(np.mean(res**2))),window=list(window),causal_end=causal_end,
         scope="finite timelike window, not branch-cut inversion or asymptotic theorem")
