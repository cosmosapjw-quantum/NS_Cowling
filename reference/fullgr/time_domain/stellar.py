"""Independent G15 radial grid and reduced axial/AAKS polar IVP.
M=GM_phys/c^2 sets all length/time scales; G03 equilibrium shared.
"""
import math
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.integrate import cumulative_simpson
from compose_modes.response import WaveProblem,InitialData,bump,evolve_linear,need,ResponseError,causal_limit

def grid(star,interior_cells,outer):
    need(not star.crossings and star.eos.kind=="kr_energy_polytrope" and star.eos.index==1.,"G15 smooth n=1 KR only")
    M=star.mass_geom_km;R=star.radius_km/M
    # Integrate r(s) map from an independent dense radial sampling;
    # sample in h using exact G03 dense states instead of costly inverse.
    h=np.linspace(0,1,max(1025,8*interior_cells+1))
    h=star.central_h*(1-h*h)
    q=[star.state_at_enthalpy(float(v)) for v in h]
    r=np.array([v.r_km/M for v in q]);ph=np.array([v.Phi for v in q]);la=np.array([v.Lambda for v in q])
    mm=np.array([v.m_geom_km/M for v in q]);e=np.array([v.epsilon*M*M for v in q]);p=np.array([v.pressure*M*M for v in q]);chi=np.array([v.chi_eq for v in q])
    s=cumulative_simpson(np.exp(la-ph),x=r,initial=0.);ss=float(s[-1]);dx=ss/interior_cells;N=math.ceil(outer/dx)
    need(N<=40000 and N>interior_cells+8,"finite domain grid")
    x=np.arange(N+1)*dx;rs=np.empty(N+1);rs[:interior_cells+1]=PchipInterpolator(s,r)(x[:interior_cells+1])
    rs[interior_cells]=R
    a=np.arange(interior_cells+1,N+1);delta=x[a]-ss
    re=R+delta
    for _ in range(12):
        f=(re-R)+2*np.log((re-2)/(R-2))-delta
        re-=f*(1-2/re)
    rs[a]=re
    data=dict(s=x,r=rs,R=R,ss=ss,ns=interior_cells,background=star.identity,M=M,
              geometry_samples=len(q),map_residual=float(np.max(abs((re-R)+2*np.log((re-2)/(R-2))-delta))))
    for name,vals,ext in [("m",mm,np.ones(len(a))),("e",e,np.zeros(len(a))),("p",p,np.zeros(len(a))),
       ("phi",ph,.5*np.log1p(-2/re)),("lambda",la,-.5*np.log1p(-2/re)),("chi",chi,np.zeros(len(a)))]:
        z=np.empty(N+1);z[:interior_cells+1]=PchipInterpolator(r,vals)(rs[:interior_cells+1]);z[a]=ext;data[name]=z
    data["m"][interior_cells]=1.;data["e"][interior_cells]=data["p"][interior_cells]=data["chi"][interior_cells]=0.
    return data

def axial_problem(g,ell=2):
    r=g["r"][1:];m=g["m"][1:];e=g["e"][1:];p=g["p"][1:];A=np.exp(2*g["phi"][1:])
    V=np.r_[0.,A*(ell*(ell+1)/r**2-6*m/r**3+4*math.pi*(e-p))]
    return WaveProblem(g["s"],V,"axial",dict(background=g["background"],ell=ell))

def axial_monitor(g,ell=2):
    # Use CPM variable Psi, h0=F Psi+r Psi_s, h1=r Psi_t/F.
    # A distinct discrete constraint evaluates radial first derivative of
    # reconstructed h0 and second time derivative of Psi.
    r=g["r"];F=np.exp(g["phi"]-g["lambda"]);A=np.exp(2*g["phi"]);h=g["s"][1]
    def f(t,prev,u,nxt,dt):
        us=(u[2:]-u[:-2])/(2*h);h0=F[1:-1]*u[1:-1]+r[1:-1]*us
        h0r=(h0[2:]-h0[:-2])/(2*h*F[2:-2])
        utt=(nxt-2*u+prev)/dt**2
        I=slice(2,-2);hr=h0[1:-1]
        t1=h0r;t2=2*hr/r[I];t3=r[I]*utt[I]/F[I];t4=A[I]*(ell*(ell+1)-2)*u[I]/(r[I]*F[I])
        # Restrict away from singular center/surface and boundary stencil.
        mask=(g["s"][I]>max(.2,4*h))&(abs(g["s"][I]-g["ss"])>4*h)&(g["s"][I]<min(g["s"][-1]-4*h,g["ss"]+25))
        num=np.linalg.norm((t1-t2-t3-t4)[mask]);den=sum(np.linalg.norm(z[mask]) for z in (t1,t2,t3,t4))
        return dict(t=t,relative_constraint=float(num/max(den,1e-30)),absolute_constraint=float(num*math.sqrt(h)),normalization=float(den*math.sqrt(h)))
    return f

class PolarAAKS:
    """AAKS Eqs 14–17 and 28/31, full S,F,H wave system.
    Time-symmetric compact exact-continuum Hamiltonian data.
    Only smooth equilibrium energy polytrope with ell=2.
    """
    def __init__(self,g,ell=2):
        need(ell==2,"scoped quadrupole")
        self.g=g;self.s=g["s"];self.ns=g["ns"];self.h=self.s[1];self.r=g["r"]
        r=g["r"][1:];m=g["m"][1:];e=g["e"][1:];p=g["p"][1:]
        ph=g["phi"][1:];la=g["lambda"][1:];chi=g["chi"][1:];E=np.exp(2*ph);B=np.exp(2*la)
        Q=m+4*math.pi*r**3*p;G=np.exp(ph+la);n=(ell-1)*(ell+2)/2
        self.n=n;self.E=E;self.G=G
        # evolution: S_tt=S_ss+aS S+bS F; F_tt=F_ss+aF F+bF S+cF H.
        self.aS=2*E/r**3*(2*math.pi*r**3*(e+3*p)+m-(n+1)*r)
        self.bS=4*E**2/r**5*(Q**2/(r-2*m)+4*math.pi*e*r**3-3*m)
        self.aF=2*E/r**3*(2*math.pi*r**3*(3*e+p)+m-(n+1)*r)
        self.bF=2*(4*math.pi*r*r*(e+p)-1/B)
        # Multiply H equation by chi before taking surface limit.
        self.cF=np.zeros_like(r);I=slice(0,self.ns-1)
        self.cF[I]=-8*math.pi*(e[I]+p[I])*r[I]*E[I]*(chi[I]-1)/chi[I]
        self.chi=chi[I];self.hd=(G/r**2*(Q*(chi-1)+2*chi*(r-2*m)))[I]
        self.ha=(2*E/r**2*(2*math.pi*r*r*(e+p)*(3*chi+1)-(n+1)*chi))[I]
        fac=Q*(chi-1)*np.exp(la-ph)/(2*r)
        self.hF1=(-fac*E/r**2)[I];self.hS1=fac[I]
        self.hS0=-(Q**2/(r*r*(r-2*m))*(chi+1)-Q/(2*r*r)*(chi-1)-4*math.pi*r*(3*p+e)*chi)[I]
        self.hF0=-(E/r**2*(2*Q**2/(r*r*(r-2*m))-Q/(2*r*r)*(chi-1)-4*math.pi*r*(3*p+e)*chi))[I]
        self.c1=-G*Q/r**2
        self.c2=E/r**3*(12*math.pi*r**3*e-m-2*(n+1)*r)
        self.c3=-r/G
        self.c4=8*math.pi*r*r*(e+p)-(n+3)+4*m/r
        self.c5=np.zeros_like(r);self.c5[I]=8*math.pi*r[I]*E[I]*(e[I]+p[I])/chi[I]
        # exact surface limit (e+p)/chi= Mgeom^2/(2 Kphysical)
        # In dimensionless units EOS p=(K/Mgeom^2)e^2.
        self.c5[self.ns-1]=8*math.pi*g["R"]*E[self.ns-1]*g["M"]**2/(200.)
    def initial(self,kind,*,center=None,width=None):
        s=self.s;ns=self.ns;h=self.h;R=self.g["R"];S=np.zeros_like(s);F=S.copy();H=np.zeros(ns+1)
        if kind=="fluid":
            c=self.g["ss"]*.55 if center is None else center
            w=self.g["ss"]*.38 if width is None else width
            need(0<c-w<c+w<self.g["ss"],"interior support")
            F,dF,ddF=bump(s,c,w)
            z=ddF[1:ns]+self.c1[:ns-1]*dF[1:ns]+self.c2[:ns-1]*F[1:ns]
            H[1:ns]=-z/self.c5[:ns-1]
        elif kind=="spacetime":
            c=self.g["ss"]+12 if center is None else center;w=5 if width is None else width
            need(self.g["ss"]<c-w<c+w<s[-1],"vacuum support")
            Z,Zs,Zss=bump(s,c,w);I=np.flatnonzero(Z!=0);r=self.r[I];f=1-2/r;n=self.n
            num=n*(n+1)*r*r+3*n*r+6;den=r*(n*r+3)
            a=num/den;ap=((2*n*(n+1)*r+3*n)*den-num*(2*n*r+3))/den**2
            F[I]=r*Zs[I]+a*Z[I];Fs=r*Zss[I]+(f+a)*Zs[I]+ap*f*Z[I]
            S[I]=(n+1)*(n*r+3)/r**3*Z[I]+Fs/r-((n+2)*r-1)/r**3*F[I]
        else:raise ResponseError("initial kind")
        return InitialData(np.stack([S,F]),np.zeros((2,len(s))),dict(kind=kind,support_right=c+w,initial_Ht_zero=True),H)
    def constraint(self,S,F,H):
        h=self.h;ns=self.ns
        # independent 4th order derivative, not evolution stencil; no
        # derivative across fluid surface or singular center.
        d1=lambda a:(a[:-4]-8*a[1:-3]+8*a[3:-1]-a[4:])/(12*h)
        d2=lambda a:(-a[:-4]+16*a[1:-3]-30*a[2:-2]+16*a[3:-1]-a[4:])/(12*h*h)
        Hp=np.zeros_like(F);Hp[:ns+1]=H;J=slice(1,-2)
        terms=[d2(F),self.c1[J]*d1(F),self.c2[J]*F[2:-2],self.c3[J]*d1(S),self.c4[J]*S[2:-2],self.c5[J]*Hp[2:-2]]
        ids=np.arange(2,len(F)-2);mask=(self.s[ids]>.35)&(abs(self.s[ids]-self.g["ss"])>.35)&(self.s[ids]<self.s[-1]-.35)
        num=np.linalg.norm(sum(terms)[mask])*math.sqrt(h)
        den=sum(np.linalg.norm(v[mask]) for v in terms)*math.sqrt(h)
        return float(num),float(num/max(den,1e-30))
    def rhs(self,S,F,H):
        h=self.h;ns=self.ns;R=self.g["R"];n=self.n
        d=lambda u:(u[2:]-u[:-2])/(2*h)
        dd=lambda u:(u[2:]-2*u[1:-1]+u[:-2])/h**2
        dS=d(S);dF=d(F)
        a=dd(S)+self.aS[:-1]*S[1:-1]+self.bS[:-1]*F[1:-1]
        b=dd(F)+self.aF[:-1]*F[1:-1]+self.bF[:-1]*S[1:-1]
        b[:ns-1]+=self.cF[:ns-1]*H[1:ns]
        b[ns-1]=dF[ns-1]/R**2+R*dS[ns-1]+3*(1-2/R)/R**3*F[ns]+(n+1)*S[ns]
        c=np.empty(ns-1+1);c[:ns-1]=self.chi*dd(H)+self.hd*d(H)+self.ha*H[1:ns]+self.hF1*dF[:ns-1]+self.hS1*dS[:ns-1]+self.hS0*S[1:ns]+self.hF0*F[1:ns]
        # AAKS 28: backward second-order derivative at exact surface.
        Hs=(3*H[-1]-4*H[-2]+H[-3])/(2*h)
        c[-1]=-Hs/R**2+dF[ns-1]/(2*R**3)-dS[ns-1]/(2*(R-2))-(R+2)*F[ns]/(2*R**5)-S[ns]/(2*R*(R-2))
        return a,b,c
    def evolve(self,initial,T,*,courant=.25,radii=(40.,60.),stride=4,max_evaluations=200000,monitor_stride=128):
        need(0<courant<=.35,"polar CFL")
        h=self.h;s=self.s;dt=courant*h;steps=int(T/dt);need(steps+1<=max_evaluations,"RESOURCE_LIMIT")
        S,F=np.asarray(initial.metric,float).copy();H=np.asarray(initial.fluid,float).copy()
        need(S.shape==F.shape==s.shape and H.shape==(self.ns+1,) and np.all(initial.velocity==0),"time symmetric constraint data")
        c0=self.constraint(S,F,H);need(c0[1]<.05,"initial constraint violation")
        need(max(abs(S[0]),abs(F[0]),abs(H[0]),abs(S[-1]),abs(F[-1]))==0,"regular/compact initial constraint")
        rr=np.array(radii,float);ix=np.floor(rr/h).astype(int);fr=rr/h-ix
        need(np.all(ix>self.ns+2) and np.all(ix<len(s)-3),"vacuum extraction")
        def wave(a,b):
            j=np.arange(ix.min(),ix.max()+2);r=self.r[j]
            fs=(b[j+1]-b[j-1])/(2*h)
            z=(-fs/r+((self.n+2)*r-1)/r**3*b[j]+a[j])*r**3/((self.n+1)*(self.n*r+3))
            return (1-fr)*z[ix-j[0]]+fr*z[ix-j[0]+1]
        a,b,c=self.rhs(S,F,H)
        u=S.copy();v=F.copy();w=H.copy()
        u[1:-1]+=.5*dt*dt*a;v[1:-1]+=.5*dt*dt*b;w[1:]+=.5*dt*dt*c
        times=[0.];waves=[wave(S,F)];monitor=[dict(t=0.,absolute=c0[0],relative=c0[1])]
        for j in range(1,steps+1):
            a,b,c=self.rhs(u,v,w)
            U=np.zeros_like(u);V=np.zeros_like(v);W=np.zeros_like(w)
            U[1:-1]=2*u[1:-1]-S[1:-1]+dt*dt*a
            V[1:-1]=2*v[1:-1]-F[1:-1]+dt*dt*b
            W[1:]=2*w[1:]-H[1:]+dt*dt*c
            if j%stride==0:times.append(j*dt);waves.append(wave(u,v))
            if j%monitor_stride==0 or j==steps:
                need(np.isfinite(U).all() and np.isfinite(V).all() and np.isfinite(W).all() and max(np.max(abs(U)),np.max(abs(V)),np.max(abs(W)))<1e6,"RESPONSE_UNRESOLVED polar instability")
                ca,cr=self.constraint(u,v,w);monitor.append(dict(t=j*dt,absolute=ca,relative=cr))
            S,F,H,u,v,w=u,v,w,U,V,W
        return dict(t=np.array(times),waveform=np.array(waves),radii=rr,dt=dt,h=h,monitor=monitor,
            causal_limit=[causal_limit(s[-1],initial.constraint_solution["support_right"],x) for x in rr],
            initial_constraint=c0,operator_evaluations=steps+1,point_updates=(steps+1)*(2*(len(s)-2)+self.ns),grid_points=len(s),scope="AAKS smooth barotropic time-symmetric data; no general gauge or interface IVP")

class ConstrainedPolarAAKS(PolarAAKS):
    """AAKS 18–19: eliminate H using Hamiltonian in material.
    Free vacuum metric evolution retained. Independent H-equation residual
    can be checked from reconstructed fluid; no constraint-PASS by definition.
    """
    def h_reconstruct(self,S,F):
        ns=self.ns;h=self.h
        d1=(F[2:ns+1]-F[:ns-1])/(2*h)
        d2=(F[2:ns+1]-2*F[1:ns]+F[:ns-1])/h**2
        ds=(S[2:ns+1]-S[:ns-1])/(2*h)
        H=np.zeros(ns+1)
        H[1:ns]=-(d2+self.c1[:ns-1]*d1+self.c2[:ns-1]*F[1:ns]+self.c3[:ns-1]*ds+self.c4[:ns-1]*S[1:ns])/self.c5[:ns-1]
        i=ns-1
        # one-sided interior second derivative (4-point order 2)
        d2s=(2*F[ns]-5*F[ns-1]+4*F[ns-2]-F[ns-3])/h**2
        d1s=(F[ns+1]-F[ns-1])/(2*h);dss=(S[ns+1]-S[ns-1])/(2*h)
        H[-1]=-(d2s+self.c1[i]*d1s+self.c2[i]*F[ns]+self.c3[i]*dss+self.c4[i]*S[ns])/self.c5[i]
        return H
    def rhs(self,S,F,H):
        h=self.h;ns=self.ns;R=self.g["R"];n=self.n
        d=lambda u:(u[2:]-u[:-2])/(2*h)
        dd=lambda u:(u[2:]-2*u[1:-1]+u[:-2])/h**2
        dS=d(S);dF=d(F);ddF=dd(F);j=ns-1
        a=dd(S)+self.aS[:-1]*S[1:-1]+self.bS[:-1]*F[1:-1]
        b=ddF+self.aF[:-1]*F[1:-1]+self.bF[:-1]*S[1:-1]
        z=1-self.chi
        b[:j]=self.chi*ddF[:j]-z*self.c1[:j]*dF[:j]+(self.aF[:j]-z*self.c2[:j])*F[1:ns]-z*self.c3[:j]*dS[:j]+(self.bF[:j]-z*self.c4[:j])*S[1:ns]
        # F_ss jumps, so central F_s across the surface is first order.
        Fsurf=(-3*F[ns]+4*F[ns+1]-F[ns+2])/(2*h)
        b[j]=Fsurf/R**2+R*dS[j]+3*(1-2/R)/R**3*F[ns]+(n+1)*S[ns]
        return a,b
    def evolve(self,initial,T,*,courant=.25,radii=(40.,60.),stride=4,max_evaluations=200000,monitor_stride=128):
        need(0<courant<=.35,"polar CFL")
        h=self.h;s=self.s;dt=courant*h;steps=int(T/dt);need(steps+1<=max_evaluations,"RESOURCE_LIMIT")
        metric=np.asarray(initial.metric,float);velocity=np.asarray(initial.velocity,float)
        H=np.asarray(initial.fluid,float)
        need(metric.shape==velocity.shape==(2,len(s)) and H.shape==(self.ns+1,) and
             np.isfinite(metric).all() and np.isfinite(H).all() and np.all(velocity==0),"time symmetric constraint data")
        S,F=metric.copy()
        need(max(abs(S[0]),abs(F[0]),abs(H[0]),abs(S[-1]),abs(F[-1]))==0,"regular/compact boundary constraint")
        sr=float(initial.constraint_solution["support_right"])
        need(0<=sr<s[-1] and not np.any(metric[:,s>sr]) and not np.any(H[s[:self.ns+1]>sr]),"constraint support identity")
        c0=self.constraint(S,F,H);need(c0[1]<.05,"initial constraint violation")
        rr=np.array(radii,float);ix=np.floor(rr/h).astype(int);fr=rr/h-ix
        need(np.all(ix>self.ns+2) and np.all(ix<len(s)-3),"vacuum extraction")
        def wave(a,b):
            j=np.arange(ix.min(),ix.max()+2);r=self.r[j];fs=(b[j+1]-b[j-1])/(2*h)
            z=(-fs/r+((self.n+2)*r-1)/r**3*b[j]+a[j])*r**3/((self.n+1)*(self.n*r+3))
            return (1-fr)*z[ix-j[0]]+fr*z[ix-j[0]+1]
        a,b=self.rhs(S,F,H);u=S.copy();v=F.copy()
        u[1:-1]+=.5*dt*dt*a;v[1:-1]+=.5*dt*dt*b
        times=[0.];waves=[wave(S,F)];monitor=[dict(t=0.,absolute=c0[0],relative=c0[1])]
        for j in range(1,steps+1):
            a,b=self.rhs(u,v,None);U=np.zeros_like(u);V=np.zeros_like(v)
            U[1:-1]=2*u[1:-1]-S[1:-1]+dt*dt*a;V[1:-1]=2*v[1:-1]-F[1:-1]+dt*dt*b
            if j%stride==0:times.append(j*dt);waves.append(wave(u,v))
            if j%monitor_stride==0 or j==steps:
                need(np.isfinite(U).all() and np.isfinite(V).all() and max(np.max(abs(U)),np.max(abs(V)))<1e6,"RESPONSE_UNRESOLVED constrained polar instability")
                h0=self.h_reconstruct(S,F);h1=self.h_reconstruct(u,v);h2=self.h_reconstruct(U,V)
                ca,cr=self.constraint(u,v,h1)
                ht=(h2-2*h1+h0)/dt**2
                hr=PolarAAKS.rhs(self,u,v,h1)[2]
                # independent fluid wave equation residual on fixed interior
                # annulus, away from singular endpoints.
                mask=(self.s[1:self.ns+1]>.15*self.g["ss"])&(self.s[1:self.ns+1]<.85*self.g["ss"])
                defect=np.linalg.norm((ht[1:]-hr)[mask])*math.sqrt(h)
                norm=(np.linalg.norm(ht[1:][mask])+np.linalg.norm(hr[mask]))*math.sqrt(h)
                monitor.append(dict(t=j*dt,absolute=ca,relative=cr,H_equation_absolute=float(defect),H_equation_relative=float(defect/max(norm,1e-30))))
            S,F,u,v=u,v,U,V
        return dict(t=np.array(times),waveform=np.array(waves),radii=rr,dt=dt,h=h,monitor=monitor,
            causal_limit=[causal_limit(s[-1],initial.constraint_solution["support_right"],x) for x in rr],
            initial_constraint=c0,operator_evaluations=steps+1+len(monitor)-1,point_updates=(steps+1)*2*(len(s)-2),
            monitor_rhs_calls=len(monitor)-1,monitor_rhs_points=(len(monitor)-1)*(2*(len(s)-2)+self.ns),grid_points=len(s),
            scope="AAKS constraint-eliminated H; independent reconstructed-fluid residual; smooth barotropic only")
