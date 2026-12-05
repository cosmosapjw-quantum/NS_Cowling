"""N08 independent analytic/reference contract, no production RHS imports."""
import importlib.util
from pathlib import Path
import pytest

ROOT=Path(__file__).resolve().parents[3]
def test_reference_module_exists():
    assert (ROOT/"validation/reference/independent_cowling.py").is_file()

import ast,math,sys,json
import numpy as np
sys.path.insert(0,str(ROOT/"validation/reference"))
from independent_cowling import (constant_eos,exact_uniform,radial_background,newtonian_n1,integrate_newtonian_n1,
    newtonian_cowling_f,energy_eos,rest_mass_eos,compactness_background,spectrum,weak_matrices,discrete_mp_eigenvalues,C_SI)

@pytest.mark.parametrize("C",[.1,.2])
def test_analytic_uniform_background(C):
    eos,hc=constant_eos(C)
    for hcut in (0.,1e-4):
        b=radial_background(eos,hc,hcut=hcut)
        r,m=exact_uniform(C,hcut)
        assert b.R==pytest.approx(r,rel=1e-9) and b.M==pytest.approx(m,rel=1e-9)
        x=np.linspace(.05,1,40)*b.R;s=b.state(x)
        R0=1.;u=np.sqrt(1-2*C*x*x);s0=math.sqrt(1-2*C)
        p=eos.constant_e*(u-s0)/(3*s0-u)
        assert np.max(abs(s["p"]-p))/eos.constant_e<=1e-9
        # Finite cutoff has a different lapse normalization.
        shift=(.5*math.log1p(-2*b.M/b.R)+hcut)-.5*math.log1p(-2*C)
        assert np.max(abs(s["Phi"]-np.log((3*s0-u)/2)-shift))<=1e-9

def test_analytic_newtonian_n1():
    rho=1e15;a=newtonian_n1(rho);b=integrate_newtonian_n1(rho)
    assert b["xi_surface"]==pytest.approx(math.pi,rel=1e-11)
    assert b["R_m"]==pytest.approx(a["R_m"],rel=1e-11)
    assert b["M_kg"]==pytest.approx(a["M_kg"],rel=1e-10)
    assert b["profile_max_abs"]<1e-10

def test_analytic_incompressible_cowling():
    e,h=constant_eos(1e-5);b=radial_background(e,h)
    x=spectrum(b,128)["modes"][0]
    f0=newtonian_cowling_f(b.M*e.length_km,b.R*e.length_km)
    assert abs(x["frequency_hz"]/f0-1)<1e-3
    assert x["W_nodes"]==x["V_nodes"]==0
    assert x["matrix_residual"]<1e-8
    # Full-gravity Kelvin ell=2 coefficient is 4/5, not 2.
    assert abs(x["sigma_bar"]-math.sqrt(4/5))>.4
    with pytest.raises(ValueError,match="surface inertia"):spectrum(b,128,include_surface=False)

@pytest.mark.parametrize("C,expected",[(.1,[1.52,3.43]),(.2,[1.35,2.99])])
def test_reference_published_energy_polytrope(C,expected):
    e=energy_eos();b=compactness_background(e,C)
    assert b.M/b.R==pytest.approx(C,rel=1e-10)
    s=spectrum(b,512)
    for i,q in enumerate(s["modes"][:2]):
        assert abs(q["sigma_bar"]-expected[i])<=.01
        assert q["U_nodes"]==q["W_nodes"]==q["V_nodes"]==i
        assert q["matrix_residual"]<1e-8

@pytest.mark.parametrize("s",[.05,.15])
def test_reference_restmass_mesh_and_precision(s):
    e=rest_mass_eos();b=radial_background(e,math.log1p(2*s),hcut=1e-4)
    coarse=spectrum(b,256);fine=spectrum(b,512)
    mp=discrete_mp_eigenvalues(b,256,dps=40)
    for i,(a,z) in enumerate(zip(coarse["modes"][:2],fine["modes"][:2])):
        assert a["U_nodes"]==a["W_nodes"]==a["V_nodes"]==z["U_nodes"]==z["W_nodes"]==z["V_nodes"]==i
        assert abs(a["frequency_hz"]-z["frequency_hz"])<max(.1,1e-4*z["frequency_hz"])
        assert mp["modes"][i]["frequency_hz"]==pytest.approx(a["frequency_hz"],rel=1e-10)
        assert mp["modes"][i]["inertia_ends"]==[i,i+1]
    assert fine["surface_mass"]>0

def test_reference_scale_and_eos_semantics():
    a=energy_eos(1e35);b=energy_eos(4e35)
    h=.2
    p,e,n,nq=a.state(h)
    q,x,nn,nnq=rest_mass_eos().state(h)
    assert p==pytest.approx(e*e)
    assert not np.isclose(p,q)
    z=radial_background(a,h);y=radial_background(b,h)
    fa=spectrum(z,128)["modes"][0];fb=spectrum(y,128)["modes"][0]
    assert fa["sigma_bar"]==pytest.approx(fb["sigma_bar"],rel=1e-12)
    assert fb["frequency_hz"]/fa["frequency_hz"]==pytest.approx(2.,rel=1e-12)
    assert b.length_km/a.length_km==.5
    for kwargs in ({"hcut":h},{"hcut":-1.},{"r0":0.}):
        with pytest.raises(ValueError):radial_background(a,h,**kwargs)

def test_reference_matrix_and_surface_term():
    b=radial_background(rest_mass_eos(),math.log1p(.3),hcut=.01)
    K,B,s=weak_matrices(b,64)
    _,B0,_=weak_matrices(b,64,include_surface=False)
    D=(B-B0).toarray()
    assert D[-1,-1]==pytest.approx(s,rel=1e-14)
    assert np.count_nonzero(D)==1 and s>0
    assert np.allclose(K.toarray(),K.toarray().T,rtol=0,atol=1e-14)
    assert np.linalg.eigvalsh(B.toarray())[0]>0
    assert np.linalg.eigvalsh(K.toarray())[0]>0
    assert abs(spectrum(b,128)["modes"][0]["frequency_hz"]-spectrum(b,128,include_surface=False)["modes"][0]["frequency_hz"])>.1

def test_reference_import_independence():
    p=ROOT/"validation/reference/independent_cowling.py"
    m=ast.parse(p.read_text())
    allowed={"dataclasses","math","numpy","scipy","mpmath"}
    for x in ast.walk(m):
        if isinstance(x,ast.Import):
            assert all(y.name.split(".")[0] in allowed for y in x.names)
        if isinstance(x,ast.ImportFrom):
            assert x.level==0 and x.module.split(".")[0] in allowed
