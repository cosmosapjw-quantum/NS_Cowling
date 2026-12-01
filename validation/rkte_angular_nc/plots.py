"""Reproduce figures from preserved run outputs, from the data directory."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from diagnostics import bending
P=Path('../report/figures');P.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.22,'figure.dpi':160,'savefig.bbox':'tight','axes.spines.top':False,'axes.spines.right':False})
def save(fig,name):
    fig.tight_layout();fig.savefig(P/(name+'.pdf'));fig.savefig(P/(name+'.png'),dpi=180);plt.close(fig)
def read(n):return json.load(open(n+'.json'))
s=read('stellar_results');p=np.load('npemu_129.npz')['profile'];o=read('optics')['stars'];R=o[1]['R']
fig,ax=plt.subplots(1,2,figsize=(10,4))
u=np.linspace(-R,R,401);X,Y=np.meshgrid(u,u);rr=np.hypot(X,Y)
z=np.where(rr<=R,np.interp(rr,p[:,1],p[:,3]),np.nan)
im=ax[0].imshow(z,extent=[-R,R,-R,R],origin='lower',cmap='viridis');fig.colorbar(im,ax=ax[0],label=r'$n_B$ [fm$^{-3}$]');ax[0].set(xlabel='x [km]',ylabel='y [km]',title='Spherical density cross-section (inherited)')
for a in s:
    if a['N']==129:
        q=a['sequence'];l='npeμ' if a['muons'] else 'npe';ax[1].plot([v['R'] for v in q],[v['M'] for v in q],'.-',label=l);ax[1].plot(a['star']['R'],a['star']['M'],'s',ms=6)
ax[1].set(xlabel='R [km]',ylabel=r'M [$M_\odot$]',title='Fixed-entropy sequences (inherited)');ax[1].legend();save(fig,'01_structure')
d=np.load('N32_M8_A16.npz');old=np.load('N32_E3_A16_O20_M8_matched.npz');E=d['E'];labels=[r'$\nu_e$',r'$\bar\nu_e$',r'$\nu_\mu$',r'$\bar\nu_\mu$']
fig,ax=plt.subplots(1,2,figsize=(10,4))
for i in range(4):
    l,=ax[0].plot(E,E*d['flux'][i]/1e54,label=labels[i]);ax[0].plot(E,E*old['F'][i]/1e54,'--',color=l.get_color(),alpha=.65)
ax[0].set(xlabel=r'$E_\infty$ [MeV]',ylabel=r'Energy-bin luminosity [$10^{54}$ MeV/s]',title='Full (solid), matched (dashed)');ax[0].legend()
a=d['forces'].sum(0);b=d['oldforces'].sum(0);scale=max(np.max(abs(a[:,1])),np.max(abs(b[:,1])))
ax[1].plot(d['r'],a[:,1]/scale,label='total full');ax[1].plot(d['r'],b[:,1]/scale,'--',label='total matched');ax[1].plot(d['r'],a[:,2]/scale,label='NC full');ax[1].plot(d['r'],b[:,2]/scale,'--',label='NC matched');ax[1].set(xlabel='r [km]',ylabel='Local momentum source / peak |total|',title='Matter radial momentum source');ax[1].legend();save(fig,'02_transport')
fig,ax=plt.subplots(1,2,figsize=(10,4))
idx=int(np.argmin(abs(d['c']-.3)));im=ax[0].imshow(d['P'][idx],origin='lower',cmap='magma',vmin=0);fig.colorbar(im,ax=ax[0],label='Transition probability');ax[0].set(xlabel='Outgoing bin',ylabel='Incoming bin',title=f"Projected kernel, cos θ={d['c'][idx]:.3f}")
m=read('modes')
for shell in sorted(set(x['shell'] for x in m)):
    a=[x for x in m if x['shell']==shell];ax[1].plot([x['l'] for x in a],[100*x['op_gap'] for x in a],'o-',label=f"r={a[0]['r_km']:.2f} km")
ax[1].set(xlabel=r'Angular harmonic $\ell$',ylabel='Relative operator 2-norm gap [%]',title='Local NC relaxation, fixed matter');ax[1].legend();save(fig,'03_response')
fig,ax=plt.subplots(1,2,figsize=(10,4));m=read('material');w=np.array(m['omega']);gp=np.array(m['gp']);gpp=np.array(m['gpp']);eta=np.mean(m['eta'])
th=np.linspace(0,np.pi,300);ax[0].plot(.5*np.sin(th),.5+.5*np.cos(th),'k--',label='single-rate locus');im=ax[0].scatter(gp/(w*eta),gpp/(w*eta),c=np.log10(w),cmap='viridis');fig.colorbar(im,ax=ax[0],label=r'$\log_{10}(\omega/\mathrm{s}^{-1})$');ax[0].set(xlabel=r"$G'/(\omega\eta)$",ylabel=r"$G''/(\omega\eta)$",title='Measured normalized response');ax[0].set_aspect('equal');ax[0].legend()
ax[1].semilogx(w,m['nominal_deficit'],'o-',label='nominal');ax[1].semilogx(w,m['robust_lower_deficit'],'s--',label='lower bound (2% envelope)');ax[1].set(xlabel=r'$\omega$ [rad/s]',ylabel='Disk deficit D',title='Model-conditional dispersion bound');ax[1].legend();save(fig,'04_material')
fig,ax=plt.subplots(1,2,figsize=(10,4));h=w*w/gp
ax[0].loglog(w,h,'o-',label='measured');a,b,c=m['single_Maxwell_triple_omega'];xx=np.geomspace(a,c,200);hl=h[np.argmin(abs(w-a))];hr=h[np.argmin(abs(w-c))];ch=hl+(hr-hl)*(xx**2-a*a)/(c*c-a*a);ax[0].loglog(xx,ch,'--',label='endpoint affine chord');ax[0].set(xlabel=r'$\omega$ [rad/s]',ylabel=r"$\omega^2/G'$ [Pa$^{-1}$ s$^{-2}$]",title='One-mode necessary affine relation');ax[0].legend()
cases=[read(x) for x in ['N16_M4_A16','N32_M4_A16','N32_M8_A16','N16_M8_A32']];labs=[f"{q['N']}×{q['M']} / A{q['aq']}" for q in cases];i=np.arange(4)
ax[1].plot(i,[q['total_L']/1e55 for q in cases],'o-',label='full');ax[1].plot(i[:3],[q['compare']['old_L']/1e55 for q in cases[:3]],'s--',label='matched');ax[1].set_xticks(i,labs,rotation=20);ax[1].set(ylabel=r'$L_\infty$ [$10^{55}$ MeV/s]',title='Grid sensitivity (not extrapolated)');ax[1].legend();save(fig,'05_falsification')
fig,ax=plt.subplots(1,3,figsize=(12,3.8));normals=np.array([np.sin(np.deg2rad(10)),0,np.cos(np.deg2rad(10))])
for j,z in enumerate(o):
    B=z['bmax'];g2=1-z['u'];t=np.linspace(-B,B,301);X,Y=np.meshgrid(t,t);rho=np.hypot(X,Y)/B;psi=np.interp(np.minimum(rho,1),np.linspace(0,1,1001),bending(z['u'],np.linspace(0,1,1001)));phi=np.arctan2(Y,X);cs=normals[0]*np.sin(psi)*np.cos(phi)+normals[2]*np.cos(psi);I=g2*g2*(.05+np.exp(-(1-np.clip(cs,-1,1))/np.deg2rad(18)**2));I[rho>1]=np.nan
    im=ax[j].imshow(I,origin='lower',extent=[-B,B,-B,B],vmin=0,vmax=.31,cmap='inferno');ax[j].set(xlabel='b_x [km]',ylabel='b_y [km]',title=['npe: phase 0','npeμ: phase 0'][j]);ax[j].grid(False)
    ax[2].plot(np.array(z['phase'])/(2*np.pi),z['normalized'],label=['npe','npeμ'][j])
ax[2].set(xlabel='Rotational phase',ylabel='Flux / mean',title='Illustrative pulse');ax[2].legend();save(fig,'06_optics')
