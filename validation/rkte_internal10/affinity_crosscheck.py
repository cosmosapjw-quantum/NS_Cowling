"""Independent interpolation of the tabulated baryon chemical-potential difference.
Comparison, not a replacement for the derivative of the scalar free energy.
"""
import numpy as np,json
from scipy.interpolate import CubicSpline,PchipInterpolator
from pathlib import Path
from compose_eos.rkte_helmholtz import electron
import coupled_path as c
raw=np.load('sfho_slices.npy')
a=raw[(raw[:,1]>=.1)&(raw[:,1]<=1.1)&(raw[:,2]>=.02)&(raw[:,2]<=.13)]
a=a[np.lexsort((a[:,2],a[:,1],a[:,0]))];ts=np.unique(a[:,0]);ns=np.unique(a[:,1]);ys=np.unique(a[:,2]);Q=a[:,6].reshape(len(ts),len(ns),len(ys))
r=json.load(open('path_audit.json'));out=[]
for z in r['rate_checks']:
 T,n,Y=z['T'],z['n'],z['Y']
 # Interpolate direct Q4 along Y, log n, and T^2 using a shape-preserving piecewise cubic.
 mu=electron(n,Y,T)[0];q=PchipInterpolator(ys,Q,axis=2)(Y);q=PchipInterpolator(np.log(ns),q,axis=1)(np.log(n));qp=PchipInterpolator(ts**2,q)(T*T)
 # independently, cubic spline in Y, log n and T^2.
 q=CubicSpline(ys,Q,axis=2)(Y);q=CubicSpline(np.log(ns),q,axis=1)(np.log(n));qc=CubicSpline(ts**2,q)(T*T)
 ap=-939.56535*float(qp)-mu;ac=-939.56535*float(qc)-mu
 rp=c.src((n,T,Y,ap,8,64));rc=c.src((n,T,Y,ac,8,64));g=lambda v:float(v[0]-v[1]+v[3])
 out.append(dict(j=z['j'],a=z['a'],n=n,T=T,Y=Y,new=z['aff_new'],linear=z['aff_table'],pchip=ap,cubic=ac,net_new=z['rate8'],net_linear=z['table_rate'],net_pchip=g(rp),net_cubic=g(rc)))
Path('affinity_crosscheck.json').write_text(json.dumps(out,indent=2))
for k in ['linear','pchip','cubic']:
 print(k,'RMS',np.sqrt(np.mean([(v[k]-v['new'])**2 for v in out])),'max',max(abs(v[k]-v['new']) for v in out),'sign changes',sum(v['net_'+k]*v['net_new']<0 for v in out))
print(json.dumps(out))
