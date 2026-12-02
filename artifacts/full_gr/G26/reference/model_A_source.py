"""Reconstruct Gualtieri et al. Fig.3 model-A h and HHJ npe core coefficients, independently of Table I."""
import argparse
import hashlib
import json
import tarfile
from pathlib import Path
import re

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

C = 29979245800.
KM = 1e5
G = 6.67430e-8
MS = 1.3271244e26 / C**2 / KM
ERG = 1.602176634e-6
FAC = ERG * 1e39 * G * KM**2 / C**4
TEMPS = (0,31600000,60000000)
R = 12.17  # more digits in Kantor & Gusakov 2011, Sec III
MASS = 1.4
HBC = 197.3269804   # MeV fm
MN = 939.56542052
SURFACE_MU = 930.4  # cold catalyzed surface, MeV; independent normalization sensitivity below


def read_paths(eps, begin, end):
    paths, part = [], []
    pattern = re.compile(r"([-\d.]+) ([-\d.]+) ([ml])")
    for line in eps.splitlines()[begin-1:end]:
        m = pattern.fullmatch(line)
        if m is not None:
            if m[3]=="m":
                part=[]
            part.append([float(m[1]),float(m[2])])
        elif line=="stroke":
            if len(part)>0 and len(np.unique(part,axis=0))>1:
                paths.extend(part)
            part=[]
    a=np.array(paths)
    _,i=np.unique(a[:,0],return_index=True)
    return a[np.sort(i)]


def eos(n, mass=MN):
    # HHJ pure npe beta-equilibrium APR interpolation; ultrarelativistic degenerate electrons.
    u=n/.16
    sym=32*u**.6
    proton=brentq(lambda x:4*sym*(1-2*x)-HBC*(3*np.pi**2*n*x)**(1/3),1e-12,.499)
    mue=HBC*(3*np.pi**2*n*proton)**(1/3)
    s=.2
    den=1+s*u
    comp=15.8*u*(u-2-s)/den
    dcomp=15.8*((2*u-2-s)*den-s*u*(u-2-s))/den**2
    epsilon=n*(mass+comp+sym*(1-2*proton)**2+.75*mue*proton)
    p=n*(u*dcomp+.6*sym*(1-2*proton)**2+.25*mue*proton)
    minus_B=8*sym/n+mue/(3*n*proton)
    return epsilon,p,minus_B,(epsilon+p)/n


def thermo(radius):
    n=np.geomspace(.045,.95,2400)
    epsilon,p,b,mun=np.array([eos(v) for v in n]).T
    e_of_p=PchipInterpolator(np.log(p),np.log(epsilon))
    b_of_p=PchipInterpolator(np.log(p),np.log(b))
    mu_of_p=PchipInterpolator(np.log(p),np.log(mun))
    pc=float(np.exp(PchipInterpolator(np.log(epsilon),np.log(p))(np.log(9.26e14*C*C/ERG/1e39))))
    def rhs(r,y):
        m,pgeom=y
        e=np.exp(e_of_p(np.log(pgeom/FAC)))*FAC
        return [4*np.pi*r*r*e,-(e+pgeom)*(m+4*np.pi*r**3*pgeom)/(r*(r-2*m))]
    r0=1e-4
    ec=9.26e14*G*KM**2/C**2
    y0=[4*np.pi*ec*r0**3/3,pc*FAC-2*np.pi*(ec+pc*FAC)*(ec/3+pc*FAC)*r0*r0]
    # End once density decreases below both reported core markers.
    p_end=np.exp(PchipInterpolator(np.log(epsilon),np.log(p))(np.log(1.29e14*C*C/ERG/1e39)))
    def event(r,y):return y[1]/FAC-p_end
    event.terminal=True
    event.direction=-1
    sol=solve_ivp(rhs,(r0,14),y0,events=event,method="DOP853",rtol=1e-10,atol=[1e-12,1e-15],max_step=.05,dense_output=True)
    assert sol.success and len(sol.t_events[0])==1
    def core(x):
        rr=radius*np.asarray(x)
        r=np.clip(rr,r0,sol.t[-1])
        m,pg=sol.sol(r)
        lp=np.log(pg/FAC)
        en=np.exp(e_of_p(lp))
        rho=en*ERG*1e39/C**2
        B=-np.exp(b_of_p(lp))*ERG*1e-39 # erg cm^3
        Phi=.5*np.log1p(-2*MASS*MS/radius)+np.log(SURFACE_MU)-mu_of_p(lp)
        Lambda=-.5*np.log1p(-2*m/r)
        return rho,B,Phi,Lambda
    return core,sol.t[-1]/radius,sol.nfev


def build(src, output, rscale=R):
    radius=rscale
    archive_hash=hashlib.sha256(src.read_bytes()).hexdigest()
    if archive_hash!="3a23be0bf81f9c831cc25891f6f4d70787a6ba8f16ac23e26b0553642f4fcf09":
        raise ValueError("unexpected arXiv source release")
    with tarfile.open(src) as ar:
        tex=ar.extractfile("paper.tex").read().decode()
        for name in ("FIG1.eps","FIG3.eps"):
            raw=ar.extractfile(name).read()
            if name=="FIG1.eps":
                fig1=raw.decode("latin1")
            else:
                fig3=raw.decode("latin1")
    # Geometry of the source vector plotting axes. Long ticks at 10^-3 ... 10^1.
    ytick=np.array([11.3481,12.8475,14.3470,15.8464,17.3459])
    ydec,ybase=np.polyfit(np.arange(-3,2),ytick,1)
    x_of=lambda xx:(xx-2.3)/8.4
    def convert_h(yy):return np.power(10.,(yy-ybase)/ydec) # in 10^39 cm^-3/erg
    t_right=read_paths(fig1,7743,10433)
    t_right=t_right[(t_right[:,0]>=10.7)&(t_right[:,0]<=16.945)&(t_right[:,1]>2)&(t_right[:,1]<5.15)]
    # The right panel's axes: x spans [0,1]; y spans 1e7..1e10.
    t_right=t_right[np.argsort(t_right[:,0])]
    rx=(t_right[:,0]-10.7)/7
    logts=7+3*(t_right[:,1]-1)/7
    # Fig.1 left y for neutron critical temperature at centre; independent central lapse estimate.
    center_phi=np.log(6e8/(10**(7+3*(5.59404-1)/7)))
    # Left x tick at rho=1e14 and 5e14; vertical dotted line at X=2.75823.
    marker=1e14*5**((2.75823-1.7)/(6.7618-1.7))
    core,xend,calls=thermo(radius)
    xt=brentq(lambda x: core(x)[0]-2e14,.5,xend)
    xf=brentq(lambda x: core(x)[0]-marker,.5,xend)
    table=tex[:tex.index(r"\label{comparison}")].rsplit(r"\begin{table}",1)[-1]
    pairs=np.array(re.findall(r"\$(\d\.\d{4})\$&\$(\d\.\d{4})\$",table),float).reshape((3,3,2))
    assert list(pairs[:,0,0])==[.8309,.8008,.7088]
    report=dict(source_sha256=archive_hash,radius_km=radius,
                table_I_fR_over_c_times_2pi=pairs.tolist(),column_order=["Gualtieri2014_decoupled","Ref42_decoupled"],
                h_relative_half_stroke=10**(.01/ydec)-1,h_relative_half_printed_ordinate=10**(.00005/ydec)-1,
                nominal_table_half_last_digit=.00005, tcn_right_center_K=10**logts[0],
                EOS_TOV_calls=calls, crust_marker_figure_g_cm3=marker, x_text_density=xt, x_figure1_density=xf,
                x_fig3_dotted=x_of(9.8012), Phi_center_hydro=float(core(0.)[2]),Phi_center_neutron_figure=center_phi,
                unit="x=r/R; h scaled by 1e39 cm^-3/erg, B scaled by 1e-39 erg cm^3; product dimensionless", rows=[])
    for T,first,last in zip(TEMPS,[40889,33145,2165],[48636,40888,9438]):
        pts=read_paths(fig3,first,last)
        pts=pts[(pts[:,0]>=2.3)&(pts[:,0]<9.803)&(pts[:,1]>10.3)&(pts[:,1]<18.0)]
        pts=pts[np.argsort(pts[:,0])]
        xx=x_of(pts[:,0]); hh=convert_h(pts[:,1])
        assert np.all(np.diff(xx)>0) and np.all(np.diff(hh)<=.001) and 7200<len(xx)<8000
        lo,hi=float(xx[0]),float(xx[-1])
        xx=np.r_[0.,xx];hh=np.r_[hh[0],hh]
        fig1_edge=None
        fits={}
        if T==60000000:
            fig1_edge=float(np.interp(np.log10(T),logts[::-1],rx[::-1]))
            for k in (2,4,8,16,32):
                slope,intercept=np.polyfit(xx[-k:]-xx[-1],hh[-k:],1)
                fits[k]=float(xx[-1]-intercept/slope)
            grad=(hh[-1]-hh[-8])/(xx[-1]-xx[-8])
            root=xx[-1]-hh[-1]/grad
            assert xx[-1]<root<xx[-1]+.0001
            xx=np.r_[xx,root];hh=np.r_[hh,0.]
        rn=xx[-1]
        rho,B,Phi,Lambda=core(xx)
        report['rows'].append(dict(T=T,N=len(xx), x_first_plotted=lo,x_last_plotted=hi,x_end=rn,
                                   h_center=hh[0],h_last_plotted=convert_h(pts[-1,1]),Fig1_Tcn_cross_x=fig1_edge, thermal_root_regression_x=fits,
                                   rho_at_end=float(rho[-1]),hB_center=float(hh[0]*B[0]*1e39)))
        np.savez(output/f"model_A_T{T}.npz",x=xx,h=hh,B=B*1e39,Phi=Phi,Lambda=Lambda,rho_cgs=rho,T=T,R_km=radius,
                 thermal_edge=T==60000000)
    return report


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("source",type=Path)
    ap.add_argument("out_dir",type=Path)
    ap.add_argument("--radius",type=float,default=R)
    a=ap.parse_args()
    a.out_dir.mkdir(exist_ok=True)
    report=build(a.source,a.out_dir,a.radius)
    print(json.dumps(report,indent=2,allow_nan=False))
