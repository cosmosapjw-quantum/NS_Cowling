"""Diagnostic correction of thermally shifted equilibrium charge fraction.
Uses only source-backed beta slices; not substituted into completed star runs.
"""
import json,numpy as np
from scipy.interpolate import PchipInterpolator
from pathlib import Path
from compose_eos.rkte_lagrangian_star import EOS
rows=json.load(open('beta_slices.json'));raw=np.load('sfho_slices.npy');eos=EOS(rows,raw)
a=np.array([r for r in rows if r[2] is not None and .1584<=r[1]<=1.0]);ns=np.unique(a[:,1]);co=[];fiterr=[]
for n in ns:
 b=a[a[:,1]==n];y0=b[b[:,0]==.1,2][0];b=b[b[:,0]>.1];x=b[:,5]**2;y=b[:,2]-y0
 k=x@y/(x@x);co.append(k);fiterr.extend((y-k*x).tolist())
K=PchipInterpolator(np.log(ns),co)
r=json.load(open('reaction_results.json'));pr=np.load('reaction_source.npz')['profile'];out=[]
for v in r['sample']:
 i=np.argmin(abs(pr[:,0]/pr[-1,0]-v['a']));s=pr[i,6];n=v['n'];h=eos.props(n)[7];y0=eos.props(n)[3]
 k=float(K(np.log(n)));delta_corr=float(-h*(v['Y']-y0-k*s*s))
 out.append(dict(n=n,s=float(s),k=k,original=v['aff_model'],corrected=delta_corr,table=v['aff_table']))
err=lambda k:float(np.sqrt(np.mean([(z[k]-z['table'])**2 for z in out])))
result=dict(coefficient_range=[float(min(co)),float(max(co))],max_training_charge_res=float(max(abs(np.array(fiterr)))),original_RMS_MeV=err('original'),corrected_RMS_MeV=err('corrected'),original_sign_disagreements=sum(z['original']*z['table']<0 for z in out),corrected_sign_disagreements=sum(z['corrected']*z['table']<0 for z in out),samples=out)
Path('thermal_shift_diagnostic.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))
