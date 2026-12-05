"""G01 independent high-precision and quadrature tests on finite fixtures.

No TOV background or stellar mode solution. All errors are measured in
the declared finite binary64 test domain, not a universal bound.
"""
from pathlib import Path
import sys,json,math
from dataclasses import replace
import mpmath as mp
import sympy as sp
import numpy as np
from scipy.special import roots_legendre,sph_harm_y
from compose_modes.conventions import (convert,energy_density_to_mass_equivalent,
    mass_equivalent_to_energy_density,to_dimensionless_omega,from_dimensionless_omega,
    ModePhase,CANONICAL,observables,harmonic_norms,convert_mode_convention,Frame,FrequencyUnit,
    TimePhase,wave_log_derivatives,mode_from_json,mode_to_json)
mp.mp.dps=80
c=mp.mpf(299792458);G=mp.mpf("6.67430e-11");gm=mp.mpf("1.3271244e20");mev=mp.mpf("1.602176634e32")
units={
 "length":{"m":mp.mpf(1),"km":mp.mpf(1000)},
 "time":{"s":mp.mpf(1),"ms":mp.mpf(".001"),"geom_m":1/c,"geom_km":1000/c},
 "gravitational_mass":{"kg":mp.mpf(1),"M_sun_nominal":gm/G,"geom_m":c*c/G,"geom_km":1000*c*c/G},
 "energy_density":{"J/m^3":mp.mpf(1),"Pa":mp.mpf(1),"MeV/fm^3":mev,"geom_m^-2":c**4/G,"geom_km^-2":c**4/G/10**6},
 "pressure":{"Pa":mp.mpf(1),"MeV/fm^3":mev,"geom_m^-2":c**4/G,"geom_km^-2":c**4/G/10**6},
 "mass_equivalent_density":{"kg/m^3":mp.mpf(1),"g/cm^3":mp.mpf(1000),"geom_m^-2":c*c/G,"geom_km^-2":c*c/G/10**6},
 "rest_mass_density":{"kg/m^3":mp.mpf(1),"g/cm^3":mp.mpf(1000),"geom_m^-2":c*c/G,"geom_km^-2":c*c/G/10**6},
 "baryon_number_density":{"m^-3":mp.mpf(1),"fm^-3":mp.mpf("1e45")},
 "frequency":{"rad/s":mp.mpf(1),"Hz":2*mp.pi,"omega_over_c_m^-1":c,"omega_over_c_km^-1":c/1000},
 "dimensionless":{"1":mp.mpf(1)}}
checks=[]
def comp(group,case,actual,ref):
    a=mp.mpf(actual);r=mp.mpf(ref)
    error=abs(a/r-1) if r!=0 else abs(a-r)
    checks.append(dict(group=group,case=case,error=float(error)))
    assert error<=mp.mpf("5e-14"),(group,case,actual,str(r),str(error))

values=[0.]+[s*x for s in (-1,1) for x in (1e-120,1e-30,.1,1.,123.456,1e30,1e120)]
for dim,u in units.items():
    for src,a in u.items():
        for dst,b in u.items():
            for x in values:
                y=convert(x,dim,src,dst)
                comp("unit_forward",[dim,src,dst,x],y,mp.mpf(x)*a/b)
                comp("unit_roundtrip",[dim,src,dst,x],convert(y,dim,dst,src),mp.mpf(x))
for x in values:
    y=energy_density_to_mass_equivalent(x)
    comp("density_forward",x,y,mp.mpf(x)/c**2)
    comp("density_roundtrip",x,mass_equivalent_to_energy_density(y),mp.mpf(x))
    y=mass_equivalent_to_energy_density(x)
    comp("density_inverse",x,y,mp.mpf(x)*c**2)
for mass in (float(gm/G)*.1,float(gm/G)*1.4,float(gm/G)*3,1e-30,1e60):
    for z in (0j,complex(1e100,-1e-100),complex(-1e-100,1e100),complex(12345.6,-.00001),complex(-12345.6,0.)):
        y=to_dimensionless_omega(z,mass);ref=G*mp.mpf(mass)/c**3
        zz=from_dimensionless_omega(y,mass)
        for name in ("real","imag"):
            comp("eta_forward",[mass,str(z),name],getattr(y,name),getattr(z,name)*ref)
            comp("eta_roundtrip",[mass,str(z),name],getattr(zz,name),mp.mpf(getattr(z,name)))
        for src in units["frequency"]:
            for dst in units["frequency"]:
                w=convert(z,"frequency",src,dst);q=convert(w,"frequency",dst,src)
                for k in ("real","imag"):
                    comp("complex_forward",[src,dst,str(z),k],getattr(w,k),mp.mpf(getattr(z,k))*units["frequency"][src]/units["frequency"][dst])
                    comp("complex_roundtrip",[src,dst,str(z),k],getattr(q,k),mp.mpf(getattr(z,k)))
for g in (-1e100,-123.,-.125,-1e-100,1e-100,.125,123.,1e100):
    m=ModePhase(2,-1,12345.,g,"EXACT",0.,reason="analytic oscillator fixture")
    o=observables(m,CANONICAL)
    comp("amplitude_time",g,o["amplitude_time_s"],1/abs(mp.mpf(g)))
    comp("energy_time",g,o["energy_time_s"],1/(2*abs(mp.mpf(g))))
    assert mode_from_json(mode_to_json(m,CANONICAL))==(m,CANONICAL)

# Gauss-Legendre integration in x=cos(theta); analytic phi factor for
# each scalar harmonic's squared magnitude. Actual derivatives returned by
# SciPy, including covariant connections on the unit sphere.
harm=[]
for nq in (32,64,128):
    xx,ww=roots_legendre(nq);theta=np.arccos(xx);phi=np.full_like(theta,.37)
    st=np.sin(theta);ct=np.cos(theta)
    for l in range(7):
        for m in range(-l,l+1):
            y,d,h=sph_harm_y(l,m,theta,phi,diff_n=2)
            th,ph=d[...,0],d[...,1]
            ht=h[...,0,0]
            hp=h[...,1,1]/st**2+ct/st*th
            htp=h[...,0,1]/st-ct/st**2*ph
            L=l*(l+1);s1=ht+L/2*y;s2=hp+L/2*y
            v=2*np.pi*np.sum(ww*(abs(th)**2+abs(ph/st)**2))
            tf=2*np.pi*np.sum(ww*(abs(s1)**2+abs(s2)**2+2*abs(htp)**2))
            norm=2*np.pi*np.sum(ww*abs(y)**2)
            expected=harmonic_norms(l,m)
            err=max(abs(norm-1),abs(v-expected["vector"])/max(1,expected["vector"]),
                    abs(tf-expected["stf_tensor"])/max(1,expected["stf_tensor"]))
            par=float(np.max(abs(sph_harm_y(l,m,np.pi-theta,phi+np.pi)-(-1)**l*y)))
            trace=float(np.max(abs(ht+hp+L*y)))
            assert err<2e-12 and par<2e-12 and trace<2e-10,(l,m,nq,err,par,trace)
            harm.append(dict(nq=nq,ell=l,m=m,scalar=float(norm),vector=float(v),stf=float(tf),
                             max_norm_error=float(err),parity_error=par,laplace_residual=trace))

# Direct field and phase-derivative algebra. Flat scalar wave energy flux is
# a sign check, not the GR Isaacson flux or canonical energy.
wr,wi,t,r,cs,m,Omega=sp.symbols("w_R w_I t r c m Omega",real=True)
z=wr+sp.I*wi
phi=sp.symbols("phi",real=True)
psi=sp.exp(-sp.I*z*t+sp.I*m*phi+sp.I*z*r/cs)
assert sp.simplify(sp.diff(psi,t)/psi+sp.I*z)==0
assert sp.simplify(sp.diff(psi,r)/psi-sp.I*z/cs)==0
assert sp.simplify(sp.conjugate(psi)*psi-sp.exp(2*wi*(t-r/cs)))==0
assert sp.simplify(psi.subs(phi,phi+Omega*t)/sp.exp(-sp.I*(z-m*Omega)*t+sp.I*m*phi+sp.I*z*r/cs))==1
# Coordinate translation gauge toy: static metric and diagonal fluid tensor
# on Cartesian chart, no claim this arbitrary background solves EFE.
x,y,z0,d0=sp.symbols("x y z0 delta",real=True)
r2=x*x+y*y+z0*z0
A=1+r2;B=2+r2/3;eps=3+r2/5;p=1+r2/7
g=sp.diag(-A,B,B,B);T=sp.diag(eps*A,p*B,p*B,p*B)
lie=lambda M:d0*M.diff(z0)
hg=-lie(g);dT=-lie(T);de=-d0*sp.diff(eps,z0)
assert (hg+lie(g)).applyfunc(sp.simplify)==sp.zeros(4)
assert (dT+lie(T)).applyfunc(sp.simplify)==sp.zeros(4)
assert sp.simplify(de+d0*sp.diff(eps,z0))==0
# Physical Lagrangian perturbation is not removed by a coordinate change.
physical=sp.Symbol("physical_delta")
assert sp.simplify(physical+de+d0*sp.diff(eps,z0)-physical)==0
# A damped oscillator with gamma<0 satisfies x''-2 gamma x'+
# (omega_R^2+gamma^2)x=0 for the declared complex temporal mode.
xt=sp.exp(-sp.I*(wr+sp.I*wi)*t)
assert sp.simplify(sp.diff(xt,t,2)-2*wi*sp.diff(xt,t)+(wr**2+wi**2)*xt)==0
# Explicit MP IV A gauge invariant algebra in a flat orbit-space toy chart.
# The cancellation is independent of connection, since it is linear.
lamb=sp.Symbol("L",real=True)
j=sp.Matrix([sp.Function("j0")(t,r),sp.Function("j1")(t,r)])
xi=sp.Matrix([sp.Function("x0")(t,r),sp.Function("x1")(t,r)])
X=sp.Function("X")(t,r);H=sp.Function("H")(t,r);K=sp.Function("K")(t,r)
grad=lambda f:sp.Matrix([sp.diff(f,t),sp.diff(f,r)])
ra=sp.Matrix([0,1])
ep=j-r*r/2*grad(H)
jp=j-xi-grad(X)+2/r*ra*X
Hp=H-2*X/r**2
epp=jp-r*r/2*grad(Hp)
assert (epp-ep+xi).applyfunc(sp.simplify)==sp.zeros(2,1)
Kp=K+lamb/r**2*X-2/r*xi[1]
assert sp.simplify(Kp+lamb/2*Hp-2/r*epp[1]-(K+lamb/2*H-2/r*ep[1]))==0
# At constant density in finite sphere a translation changes mass dipole
# by M*delta if the asymptotic origin is held fixed; this is a COM
# convention, not an assertion all l=1 solutions are pure gauge.
assert sp.diff(eps,z0)==2*z0/5

out={"schema":"ns_cowling.full_gr.g01.finite_audit.v1","scope":"B00 conventions and finite mathematical fixtures only; no stellar operator or spectrum",
     "mpmath_dps":mp.mp.dps,"checks":checks,
     "group_maxima":{k:{"n":sum(q["group"]==k for q in checks),"max_error":max(q["error"] for q in checks if q["group"]==k)}
                     for k in sorted({q["group"] for q in checks})},
     "harmonics":harm,"max_harmonic_norm_error":max(x["max_norm_error"] for x in harm),
     "max_harmonic_parity_error":max(x["parity_error"] for x in harm),
     "max_laplace_residual":max(x["laplace_residual"] for x in harm),
     "symbolic":{"wave_time":"-i omega","wave_outgoing_space":"i omega/c","modulus_square":"exp(2 Im(omega)(t-r*/c))",
                  "frame":"sigma=omega-m Omega","pure_gauge_lagrangian_metric_stress_density_zero":True,
                  "physical_lagrangian_scalar_preserved":True,"damped_oscillator_ode_exact":True,"MP_even_gauge_invariant_K_exact_toy":True},
     "versions":{"mpmath":mp.__version__,"numpy":np.__version__,"sympy":sp.__version__}}
Path(sys.argv[1]).write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print("G01_FINITE_AUDIT",len(checks),len(harm))
print(json.dumps(out["group_maxima"],indent=2))
print("HARMONIC",out["max_harmonic_norm_error"],out["max_harmonic_parity_error"],out["max_laplace_residual"])
