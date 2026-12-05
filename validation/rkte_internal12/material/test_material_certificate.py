"""Independent finite diagnostics; the proof remains in E_manuscript.tex."""
import json,math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from certify_continuum import load_data,potential,matrix
P=Path(__file__).resolve().parent

def test_single_mode_fourier_and_viscosity():
    lam,H,w=.7,3.2,1.3
    storage=quad(lambda t:H*np.exp(-lam*t)*np.sin(w*t)*w,0,np.inf,epsabs=1e-11)[0]
    loss=quad(lambda t:H*np.exp(-lam*t)*np.cos(w*t)*w,0,np.inf,epsabs=1e-11)[0]
    assert np.isclose(storage,H*w*w/(lam*lam+w*w),rtol=1e-10)
    assert np.isclose(loss,H*w*lam/(lam*lam+w*w),rtol=1e-10)
    assert np.isclose(quad(lambda t:H*np.exp(-lam*t),0,np.inf)[0],H/lam)

def test_raw_grid_dual_is_not_continuum_feasible():
    y=np.array(json.loads((P/'explore.json').read_text())['dual'])
    assert potential(np.exp(-.8653843452467308),y)[0]<-1.5e-6

def test_certificate_partition_is_complete():
    spans=sorted(json.loads((P/'interval_partition.json').read_text()),key=lambda a:float(a[0]))
    assert float(spans[0][0])==-30 and float(spans[-1][1])==25
    assert all(spans[i][1]==spans[i+1][0] for i in range(len(spans)-1))
    assert all(float(row[2])>0 for row in spans)

def test_regular_witness_matches_actual_constraints():
    c=json.loads((P/'certificate.json').read_text());a,w,gp,gpp,lo,hi=load_data()
    lam,z=np.array(c['witness_support_lambda_normalized_viscosity'],float).T
    assert np.all(lam>0) and np.all(z>0) and c['witness_solvent_normalized']=='0.0'
    pred=matrix(lam)@z
    assert np.all(pred>.98) and np.all(pred<1.02)
    assert lo<hi*z.sum()<hi
    val=hi*np.sum(z*lam*np.exp(-1000*lam))
    assert np.isclose(val,float(c['regular_witness_Pa'][0]),rtol=1e-14)

def test_continuum_upper_is_stronger_and_above_witness():
    c=json.loads((P/'certificate.json').read_text());upper=float(c['continuum_upper_Pa'][1]);lower=float(c['regular_witness_Pa'][0])
    assert lower<upper<3.149163983041213
    assert (upper-lower)/lower<3e-5
    assert float(c['left_tail_margin'])>0 and float(c['right_tail_margin'])>0

def test_repaired_dual_distinct_finite_sweep():
    c=json.loads((P/'certificate.json').read_text());y=np.array(c['dual_decimal'])
    lam=np.geomspace(1e-20,1e20,200003)
    assert np.min(potential(lam,y)+float(c['delta_dimensionless']))>0

def test_passive_internal_mode_need_not_be_positive_relaxation():
    a,om=1.,3.;L=np.array([[a,-om],[om,a]]);b=np.array([1.,0.]);t=math.pi/om
    assert np.allclose((L+L.T)/2,a*np.eye(2))
    assert np.isclose(b@expm(-t*L)@b,-math.exp(-a*t))
    assert b@expm(-t*L)@b<0

if __name__=='__main__':
    import time,platform
    start=time.perf_counter();result=[]
    for name,test in list(globals().items()):
        if name.startswith('test_') and callable(test):
            test();result.append({'test':name,'passed':True})
    rec={'status':'passed','tests':result,'count':len(result),'runner':'Direct Python assertion functions; also pytest-compatible','python':platform.python_version(),'runtime_s':time.perf_counter()-start}
    (P/'tests.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2))
