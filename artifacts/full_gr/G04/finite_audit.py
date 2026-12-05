"""Actual G04 independent finite tensor and conservation checks.
All spectral data are local manufactured jets, not global eigenfunctions.
"""
import json,sys,math,os
from pathlib import Path
import numpy as np
import mpmath as mp
import sympy as sp
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.operators import *
from compose_modes.conventions import convert
from compose_eos.cowling_operator_contract import radial_rhs_native
from test_material import source_bytes
A=Path(sys.argv[1]);A.mkdir(parents=True,exist_ok=True)
native=NativeOperator(os.environ["G04_NATIVE_KERNEL"])
rng=np.random.default_rng(20261201)
def symm(a):return (a+a.swapaxes(-1,-2))/2
# Off-shell manufactured generic polynomial metric: second derivatives are
# exact derivatives of the SAME metric field, not independent random jets.
g0=np.diag([-1.7,1.3,1.4,1.6]);g0[0,2]=g0[2,0]=.09
g1=symm(rng.normal(size=(4,4,4))*.04)
g2=symm(rng.normal(size=(4,4,4,4))*.03);g2=(g2+g2.swapaxes(0,1))/2
h0=symm(rng.normal(size=(4,4))*.02);h1=symm(rng.normal(size=(4,4,4))*.02)
h2=symm(rng.normal(size=(4,4,4,4))*.02);h2=(h2+h2.swapaxes(0,1))/2
def polynomial(z,c,b,a):
    return Jet(c+np.einsum("k,kab->ab",z,b)+.5*np.einsum("k,l,klab->ab",z,z,a),
               b+np.einsum("l,klab->kab",z,a),a)
def get(z):return polynomial(z,g0,g1,g2),polynomial(z,h0,h1,h2)
# Independent direct nonlinear Christoffel/Ricci loops in 70 digit arithmetic.
# No production contraction helper, differentiated by mp.diff in amplitude.
mp.mp.dps=70
def mp_einstein(g,dg,ddg):
    g=mp.matrix(g.tolist());iv=g**-1
    dg=np.asarray(dg);ddg=np.asarray(ddg)
    G={};dG={};dv={}
    for k in range(4):
        B=mp.matrix([[dg[k,a,b] for b in range(4)] for a in range(4)])
        v=-iv*B*iv
        for a in range(4):
            for b in range(4):dv[k,a,b]=v[a,b]
    for a in range(4):
        for b in range(4):
            for c in range(4):
                f=lambda d:dg[b,d,c]+dg[c,d,b]-dg[d,b,c]
                G[a,b,c]=sum(iv[a,d]*f(d) for d in range(4))/2
                for k in range(4):
                    dG[k,a,b,c]=sum(dv[k,a,d]*f(d)+iv[a,d]*(ddg[k,b,d,c]+ddg[k,c,d,b]-ddg[k,d,b,c]) for d in range(4))/2
    R=mp.matrix(4,4)
    for b in range(4):
        for c in range(4):
            R[b,c]=sum(dG[a,a,b,c]-dG[c,a,b,a]+sum(G[a,a,l]*G[l,b,c]-G[a,c,l]*G[l,b,a] for l in range(4)) for a in range(4))
    rs=sum(iv[a,b]*R[a,b] for a in range(4) for b in range(4))
    return R-g*rs/2
def mp_array(a):
    return np.vectorize(lambda x:mp.mpf(float(x)),otypes=[object])(a)
cases=[]
for z in ([0.,0.,0.,0.],[.13,-.2,.08,.1],[-.25,.1,.21,-.11]):
    g,h=get(z);q=native.evaluate(g,h);py=linearize(g,h)
    # Two-sided high precision directional differentiation, independent
    # nonlinear calculation. Central perturbation size 1e-25.
    d=mp.mpf("1e-25")
    ga=[mp_array(x) for x in g.checked(True)]
    ha=[mp_array(x.real) for x in h.checked()]
    hi=mp_einstein(*[a+d*b for a,b in zip(ga,ha)])
    lo=mp_einstein(*[a-d*b for a,b in zip(ga,ha)])
    oracle=np.array(((hi-lo)/(2*d)).tolist(),float)
    rel=float(np.max(abs(q["delta_G"]-oracle))/np.max(abs(oracle)))
    assert rel<5e-13
    cases.append(dict(z=z,native_mp_rel=rel,native_python_abs=float(np.max(abs(q["delta_G"]-py["delta_G"])))))
# Off-shell Bianchi, varied mixed Einstein tensor includes inverse variation.
# Numerically differentiate full point evaluator along the manufactured field.
z=np.array([.13,-.2,.08,.1]);g,h=get(z)
def mixed(z):
    a,b=get(z);q=native.evaluate(a,b)
    inv=np.linalg.inv(a.value);di=-inv@b.value@inv
    return inv@q["G"],inv@q["delta_G"]+di@q["G"],q
S,Sd,q=mixed(z)
bianchi=[]
for step in (1e-2,3e-3,1e-3,3e-4,1e-4,3e-5,1e-5):
    dS=np.zeros((4,4,4),complex)
    for k in range(4):
        dz=np.zeros(4);dz[k]=step
        dS[k]=(mixed(z+dz)[1]-mixed(z-dz)[1])/(2*step)
    full=varied_divergence(S,dS,Sd,q["Gamma"],q["delta_Gamma"])
    wrong=mixed_divergence(Sd,dS,q["Gamma"])
    bianchi.append(dict(step=step,full_norm=float(np.max(abs(full))),missing_connection_norm=float(np.max(abs(wrong)))))
assert bianchi[-1]["full_norm"]<1e-10 and bianchi[-1]["missing_connection_norm"]>1e-5
assert bianchi[3]["full_norm"]<bianchi[0]["full_norm"]/100
# Exact flat Cartesian plane gravitational wave: transverse traceless, null
# wavevector. Real polarization amplitude, harmonic complex derivatives.
g=Jet(np.diag([-1.,1.,1.,1.]),np.zeros((4,4,4)),np.zeros((4,4,4,4)))
h=np.diag([0.,.01,-.01,0.]);k=np.array([-.7,0,0,.7])
j=Jet(h,1j*np.einsum("a,ij->aij",k,h),-np.einsum("a,b,ij->abij",k,k,h))
tt=native.evaluate(g,j)
assert np.max(abs(tt["delta_G"]))<1e-15
kw=k.copy();kw[3]=.6
bad=Jet(h,1j*np.einsum("a,ij->aij",kw,h),-np.einsum("a,b,ij->abij",kw,kw,h))
tt_bad=float(np.max(abs(native.evaluate(g,bad)["delta_G"])))
assert tt_bad>1e-4
# Actual G03 analytic stars and source-locked backgrounds.
bg=[];stars={}
for label,Q,h in (("analytic",.05,.23),("poly",0.,.15)):
    b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=Q),completion="declared_analytic_to_zero"),central_h=h)
    stars[label]=b
for name,n in (("smooth",.54),("M2",.30385128926615257),("M3",.192510767556007)):
    model=MaterialModel.from_locked_representation(*source_bytes(name))
    stars[name]=solve_background(BackgroundEOS.from_material(model),central_density_fm3=n)
radial=[];gauge=[];cowling=[];axial=[]
# Pure gauge time shift: zeta^0=a(t,r,theta,phi), h=-L_zeta g,
# xi=zeta, so Delta g=0 and delta T=-L_zeta T. Since g is static,
# jet needs only second background derivatives and third zeta derivatives.
def time_gauge_jet(g):
    a,d,dd=g.checked(True)
    v=np.array([.02,-.03,.015,.01])
    v2=symm(np.arange(16).reshape(4,4)*.0001)
    v3=np.zeros((4,4,4));v3[1,1,1]=.0002;v3[0,0,0]=-.0003
    def L(u,grad):return np.outer(u[:,0],grad)+np.outer(grad,u[0,:])
    h=-L(a,v)
    dh=np.stack([-L(d[k],v)-L(a,v2[k]) for k in range(4)])
    ddh=np.empty((4,4,4,4))
    for k in range(4):
        for l in range(4):
            ddh[k,l]=-L(dd[k,l],v)-L(d[k],v2[l])-L(d[l],v2[k])-L(a,v3[k,l])
    x=np.array([.001,0,0,0]);dx=np.zeros((4,4));dx[:,0]=v
    return Jet(h,dh,ddh),x,dx
for name,b in stars.items():
    bg.append(dict(name=name,summary=b.summary()))
    for frac in (.02,.13,.4,.61,.83,.97):
        q=b.state_at_radius(b.radius_km*frac)
        for closure in (("equilibrated","frozen_composition") if name in ("analytic","poly") else ("equilibrated",)):
            c=EquationContract(b,closure,0,0,"polar",native=native)
            for om in (1000.-2j,20000.+3j):
                # Physical amplitude scale chosen once; local radial jet, not a mode.
                data=RadialData(.01+.002j,1e-7-2e-8j,.0001j)
                z=c.constraint_residual(data,om,q.r_km)
                assert z["max_scaled_einstein_residual"]<1e-8
                assert abs(z["euler_residual"])<1e-12
                assert abs(z["baryon_residual"])<1e-12
                radial.append(dict(name=name,r=q.r_km,closure=closure,omega=[om.real,om.imag],
                  background_residual=z["background_residual"],scaled_E=z["max_scaled_einstein_residual"],
                  Euler=abs(z["euler_residual"]),baryon=abs(z["baryon_residual"]),
                  normalization=abs(z["normalization_residual"]),
                  residual_components=[[float(abs(v)) for v in row] for row in z["einstein_residual"]]))
        g=spherical_metric_jet(q,1.1);h,x,dx=time_gauge_jet(g)
        u=np.array([math.exp(-q.Phi),0,0,0]);du=np.zeros((4,4));du[1,0]=-q.dPhi_dr*u[0]
        grad=lambda a:np.array([0.,a,0.,0.])
        mat=matter_perturbation_map(g,h,u,du,q.n,q.epsilon,q.pressure,(q.epsilon+q.pressure)*q.chi_eq,
          grad(q.dn_dr),grad(q.de_dr),grad(q.dP_dr),x,dx)
        cur=native.evaluate(g,h)
        E=orthonormal(cur["delta_G"]-KAPPA*mat["delta_T"],g.value)
        assert abs(mat["compression"])<1e-14 and np.max(abs(E))<1e-12
        gauge.append(dict(name=name,r=q.r_km,compression=abs(mat["compression"]),
            metric_variation_norm=float(np.max(abs(orthonormal(cur["delta_G"],g.value)))),
            E_norm=float(np.max(abs(E)))))
        # Explicit frozen metric compare to actual historical ell=2 kernel,
        # transforming unscaled W,V to w=W/r^3,v=V/r^2 and derivatives back.
        r=q.r_km;f=1234.;w=.04;v=-.013;ell=2
        W=w*r**3;V=v*r*r
        Wp,Vp=cowling_rhs(q,ell,W,V,2*math.pi*f)
        from types import SimpleNamespace
        # N04 _coefficients accepts a dict; keys checked by actual old kernel.
        st=dict(r_km=r,Phi=q.Phi,lambda_metric=q.Lambda,dPhi_dr_km=q.dPhi_dr,cs2_over_c2=q.chi_eq)
        old=radial_rhs_native(st,[w,v],f)
        new=np.array([Wp/r**3-3*w/r,Vp/r**2-2*v/r]).real
        err=float(np.max(abs(new-old))/max(np.max(abs(old)),1e-300))
        assert err<2e-10
        cowling.append(dict(name=name,r=r,old=list(map(float,old)),new=list(map(float,new)),relative=err))
    # Pure gauge exterior: delta G itself zero.
    for r in (1.01*b.radius_km,2*b.radius_km,10*b.radius_km):
        q=b.state_at_radius(r);g=spherical_metric_jet(q,1.1);h,_,_=time_gauge_jet(g)
        z=native.evaluate(g,h)
        e=float(np.max(abs(orthonormal(z["delta_G"],g.value))))
        bg_e=float(np.max(abs(orthonormal(z["G"],g.value))))
        assert e<1e-13 and bg_e<1e-13
        gauge.append(dict(name=name+"_vacuum",r=r,E_norm=e,background_residual=bg_e))
# Vacuum axial local RW reconstruction using independent analytic Schwarzschild
# coefficients and ordinary radial jet. m=0 only here; G08 owns interior
# material axial operator and full mode BVP.
theta=sp.symbols("theta",real=True)
for ell in (2,3,4):
    Y=sp.legendre(ell,sp.cos(theta))*sp.sqrt(sp.Rational(2*ell+1,1)/(4*sp.pi))
    X=sp.sin(theta)*sp.diff(Y,theta)
    ang=[float(sp.diff(X,theta,i).subs(theta,1.1)) for i in range(3)]
    b=stars["analytic"]
    for frac in (1.05,2.,5.):
        q=b.state_at_radius(b.radius_km*frac);r=q.r_km;M=q.m_geom_km
        om=(23000.-100j)/C_KM;Z=.02+.003j;Z1=-.004+.001j
        f=1-2*M/r;fp=2*M/r**2;fpp=-4*M/r**3
        L=ell*(ell+1);pot=f*(L/r**2-6*M/r**3)
        pot1=fp*(L/r**2-6*M/r**3)+f*(-2*L/r**3+18*M/r**4)
        a=fp/f;bcoef=(om*om-pot)/f**2
        a1=fpp/f-a*a;b1=-pot1/f**2-2*a*bcoef
        Z2=-a*Z1-bcoef*Z;Z3=-a1*Z1-a*Z2-b1*Z-bcoef*Z1
        F=r*Z;F1=Z+r*Z1;F2=2*Z1+r*Z2;F3=3*Z2+r*Z3
        rj=(F/f,F1/f-F*fp/f**2,F2/f-2*F1*fp/f**2+F*(2*fp**2/f**3-fpp/f**2))
        tj=(1j*f/om*F1,1j/om*(fp*F1+f*F2),1j/om*(fpp*F1+2*fp*F2+f*F3))
        hg=np.zeros((4,4),complex);dh=np.zeros((4,4,4),complex);ddh=np.zeros((4,4,4,4),complex)
        for i,v in ((0,tj),(1,rj)):
            for a,bidx in ((i,3),(3,i)):
                hg[a,bidx]=v[0]*ang[0]
                dh[0,a,bidx]=-1j*om*hg[a,bidx];dh[1,a,bidx]=v[1]*ang[0];dh[2,a,bidx]=v[0]*ang[1]
                ddh[0,0,a,bidx]=-om**2*hg[a,bidx];ddh[1,1,a,bidx]=v[2]*ang[0];ddh[2,2,a,bidx]=v[0]*ang[2]
                for k,l,val in ((0,1,-1j*om*dh[1,a,bidx]),(0,2,-1j*om*dh[2,a,bidx]),(1,2,v[1]*ang[1])):
                    ddh[k,l,a,bidx]=ddh[l,k,a,bidx]=val
        metric=spherical_metric_jet(q,1.1);z=native.evaluate(metric,Jet(hg,dh,ddh))
        err=float(np.max(abs(orthonormal(z["delta_G"],metric.value))))
        # Independent mutation of sign in h0 reconstruction.
        hb=hg.copy();db=dh.copy();ddb=ddh.copy()
        for a,bidx in ((0,3),(3,0)):hb[a,bidx]*=-1;db[:,a,bidx]*=-1;ddb[:,:,a,bidx]*=-1
        wrong=float(np.max(abs(orthonormal(native.evaluate(metric,Jet(hb,db,ddb))["delta_G"],metric.value))))
        assert err<1e-12,(ell,frac,err)
        assert wrong>1e-8
        axial.append(dict(ell=ell,r=r,residual=err,wrong_sign_residual=wrong,potential=pot))
# Weak field actual low compactness sequence using self-bound constant density
# geometry provides static background; compare local full radial coefficient
# (not full material oscillations of incompressible geometry).
weak=[]
for C in (1e-2,1e-3,1e-4,1e-5,1e-6):
    R=12.;e=3*C/(4*math.pi*R**2);a=math.sqrt(1-2*C);pc=e*(1-a)/(3*a-1)
    from compose_modes.background import FAC
    b=solve_background(BackgroundEOS.from_material(MaterialModel.geometry_only(e/FAC,2*pc/FAC)),central_h=math.log1p(pc/e))
    q=b.state_at_radius(.5*b.radius_km);r=q.r_km;g=q.dPhi_dr;H=q.epsilon+q.pressure;om2=C/R**2
    full=H*(g*g+4*g/r-KAPPA*math.exp(2*q.Lambda)*q.pressure+om2*math.exp(2*(q.Lambda-q.Phi)))
    newton=q.epsilon*(4*q.m_geom_km/r**3+om2)
    cow=newton-4*math.pi*q.epsilon**2
    weak.append(dict(C=C,relative_full_vs_Newton=abs(full/newton-1),newton_full=newton,newton_cowling=cow,
                    cowling_fractional_difference=(newton-cow)/newton))
assert weak[-1]["relative_full_vs_Newton"]<1e-5 and weak[-1]["relative_full_vs_Newton"]<weak[0]["relative_full_vs_Newton"]/1000
# Radial-scale/cancellation probe: compare the native linearized curvature
# to high-precision nonlinear directional differentiation of the same stored
# binary64 point jet. This does not improve the precision of G03 inputs.
scale_checks=[]
b=stars["analytic"]
for frac in (1e-4,1e-3,1e-2,.1,.9):
    r=b.radius_km*frac;q=b.state_at_radius(r)
    c=EquationContract(b,"equilibrated",0,0,"polar",native=native)
    x=.001*r;D=-3*(q.epsilon+q.pressure)*q.chi_eq*.001
    z=c.constraint_residual(RadialData(x,D,.0002j),12345.-.5j,r)
    g=z["metric"];h=z["perturbation"];q0=native.evaluate(g,h)
    ga=[mp_array(x) for x in g.checked(True)]
    hp=h.checked();d=mp.mpf("1e-25")
    refs=[]
    for part in ("real","imag"):
        ha=[mp_array(getattr(x,part)) for x in hp]
        plus=mp_einstein(*[a+d*b for a,b in zip(ga,ha)])
        minus=mp_einstein(*[a-d*b for a,b in zip(ga,ha)])
        refs.append(np.array(((plus-minus)/(2*d)).tolist(),float))
    ref=refs[0]+1j*refs[1]
    delta=orthonormal(q0["delta_G"]-ref,g.value)
    denom=max(np.max(abs(orthonormal(ref,g.value))),1e-300)
    scale_checks.append(dict(r_over_R=frac,r=r,relative_native_vs_mp=float(np.max(abs(delta))/denom),
       native_E_scaled=z["max_scaled_einstein_residual"],
       mp_E_scaled=float(np.max(abs(orthonormal(ref-KAPPA*z["matter_variations"]["delta_T"],g.value)))/denom)))
assert max(x["relative_native_vs_mp"] for x in scale_checks)<1e-7
out=dict(schema="ns_cowling.full_gr.g04.finite_audit.v1",scope="smooth point jets, finite-frequency radial reduced checks, vacuum axial reconstruction, no global mode solve",
         native_sha256=native.sha256,high_precision=cases,mp_dps=mp.mp.dps,seed=20261201,
         radial_precision_ladder=scale_checks,offshell_bianchi=bianchi,flat_TT=dict(residual=float(np.max(abs(tt["delta_G"]))),off_null_mutation=tt_bad),
         backgrounds=bg,radial=radial,pure_gauge=gauge,cowling_comparison=cowling,vacuum_axial=axial,weak_field=weak,
         max_radial_scaled_E=max(q["scaled_E"] for q in radial),max_baryon=max(q["baryon"] for q in radial),
         max_euler=max(q["Euler"] for q in radial),max_gauge=max(q["E_norm"] for q in gauge),
         max_cowling_relative=max(q["relative"] for q in cowling),max_axial_residual=max(q["residual"] for q in axial),
         versions=dict(numpy=np.__version__,sympy=sp.__version__,mpmath=mp.__version__))
(A/"finite_audit.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print("G04_FINITE",len(radial),len(gauge),len(cowling),len(axial),len(cases))
print("MAX", {k:v for k,v in out.items() if k.startswith("max_")})
print("BIANCHI",bianchi)
print("WEAK",weak)
print("RADIAL_PRECISION",scale_checks)
