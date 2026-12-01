from dataclasses import replace
import numpy as np
import pytest
from compose_modes.benchmark import BenchmarkCase,ReferenceResult,canonical_frequency,compare_benchmark,digest
from reference.fullgr.oracles import integrate,Counter,gauss_grid,IndependentKR

def test_canonical_frequency():
    assert canonical_frequency(1,"kHz")==pytest.approx(2000*np.pi)
    assert canonical_frequency(2+3j,"Momega",time_sign=1,mass_km=2)==pytest.approx((2-3j)*299792.458/2)
    with pytest.raises(ValueError):canonical_frequency(1,"Momega")

def fixture():
    d=digest({"rho":"total_energy/c2","closure":"equilibrated"})
    c=BenchmarkCase("v1",d,"signed_lambda",{"relative":1e-3,"absolute":1e-6},"source")
    a=ReferenceResult("production","native","source",d,"signed_lambda","1",(1.,-.01),(0.,0.))
    b=replace(a,method="Ritz",implementation_digest="reference",error=(1e-7,1e-8))
    return c,a,b

def test_signed_comparison_and_rejections():
    c,a,b=fixture()
    assert compare_benchmark(c,a,b)["status"]=="PASS_SCOPED"
    assert compare_benchmark(c,a,replace(b,value=(1.,.01)))["status"]=="BLOCKED_VALIDATION"
    assert compare_benchmark(c,a,replace(b,input_identity=digest({"rho":"rest_mass"})))["status"]=="BLOCKED_INPUT"
    assert compare_benchmark(c,a,replace(b,unit="Hz"))["status"]=="BLOCKED_INPUT"
    assert compare_benchmark(c,a,replace(b,source_digest="stale"))["status"]=="BLOCKED_VALIDATION"
    assert compare_benchmark(c,a,replace(b,implementation_digest=a.implementation_digest))["status"]=="BLOCKED_VALIDATION"
    assert compare_benchmark(c,a,replace(b,status="BLOCKED_INPUT"))["status"]=="BLOCKED_INPUT"
    assert compare_benchmark(c,a,replace(b,kind="empirical_fit"))["status"]=="BLOCKED_VALIDATION"

def test_gauss_order():
    vals=[]
    for n in (4,8):
        u=integrate(lambda x:np.array([[1j]]),np.linspace(0,1,n+1),[1],Counter())
        vals.append(abs(u[0]-np.exp(1j)))
    assert vals[0]/vals[1]>50 and vals[1]<1e-9

def test_independent_weak_field():
    b=IndependentKR(100,1,.001,Counter())
    assert abs(b.R/np.sqrt(50*np.pi)-1)<.001
    assert b.M/b.R<.001
