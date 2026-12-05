import openpyxl,numpy as np,json,hashlib
from scipy.optimize import lsq_linear
from pathlib import Path
from scipy.optimize import nnls
# finite ramp convolution driven by measured displacement. Zero prehistory after observed preload
# is a hypothesis, not inferred from dataset. Force baseline per cycle is observed.
w=openpyxl.load_workbook('Stress_relaxation_data.xlsx',read_only=True,data_only=True)
def design(t,x,l):
 z=np.zeros((len(t),len(l)))
 for j in range(1,len(t)):
  h=t[j]-t[j-1]
  if h<=0: raise ValueError('non-increasing time')
  z[j]=np.exp(-l*h)*z[j-1]+(x[j]-x[j-1])*(-np.expm1(-l*h)/(l*h))
 return np.column_stack([x,z])
rows=[];curves=[];l=np.geomspace(.003,100,64)
for i,s in enumerate(list(w)[2:]):
 raw=list(s.values)[3:];a=[]
 for k in range(3):
  z=np.array([[r[j] for j in range(2+5*k,5+5*k)] for r in raw if all(isinstance(r[j],(int,float)) for j in range(2+5*k,5+5*k))])
  # times monotone, measured displacement in mm, forces in N
  t,x,y=z.T; x=x-x[0];y=y-y[0]
  A=design(t,x,l);a.append((t,x,y,A))
 t,x,y,A=a[0];train=t<=16.;coef=nnls(A[train],y[train],maxiter=10000)[0]
 # fit complete first cycle for cross-cycle test, allowing no reset history beyond measured preload.
 cfull=nnls(A,y,maxiter=10000)[0]
 for k,(t,x,y,A) in enumerate(a):
  pred=A@(coef if k==0 else cfull);use=(t>16) if k==0 else np.ones(len(t),bool)
  rmse=np.sqrt(np.mean((pred[use]-y[use])**2));peak=np.max(y)
  # independent conditional fit with initial offset and signed memory, zero net at t=0.
  # no claim of identification; report how much prehistory flexibility helps.
  Z=np.column_stack([np.exp(-t[:,None]*l)-1])
  if k:
   delta=np.linalg.lstsq(Z[t<=16],(y-pred)[t<=16],rcond=1e-5)[0]
   held=t>16;memorypred=pred+Z@delta;mem_rmse=np.sqrt(np.mean((memorypred[held]-y[held])**2))
  else:mem_rmse=None
  rows.append(dict(sample=i+1,cycle=k+1,n=len(t),peak_N=float(peak),end_N=float(y[-1]),prediction_rmse_N=float(rmse),rmse_fraction_peak=float(rmse/peak),memory_held_rmse_N=None if mem_rmse is None else float(mem_rmse),max_displacement_mm=float(np.max(x)),fit_mode='cycle1 first16s' if k==0 else 'cycle1 entire, observed preload only'))
  ix=np.unique(np.r_[np.arange(0,len(t),12),len(t)-1]);curves.append(dict(sample=i+1,cycle=k+1,t=t[ix].tolist(),force=y[ix].tolist(),prediction=pred[ix].tolist(),displacement=x[ix].tolist()))
Path('PVA_fit_results.json').write_text(json.dumps(dict(rows=rows,curves=curves,rate_grid=l.tolist(),source_sha256=hashlib.sha256(Path('Stress_relaxation_data.xlsx').read_bytes()).hexdigest(),scope='PVA different material; nonlinear compression, unknown unload/recovery. Zero-state cross-cycle hypothesis only.'),indent=2))
print(json.dumps(rows))
