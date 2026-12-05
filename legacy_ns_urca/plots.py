from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
from matplotlib.ticker import ScalarFormatter
R=Path(__file__).resolve().parent/'results'; plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.22,'figure.dpi':150,'savefig.bbox':'tight','legend.fontsize':9,'axes.spines.top':False,'axes.spines.right':False})
c=pd.read_csv(R/'campaign.csv');a=c[c.branch==2];d=pd.read_csv(R/'dissipation.csv');p=pd.read_csv(R/'grid512_profile.csv');q=pd.read_csv(R/'grid512_quadrature.csv');seq=pd.read_csv(R/'sequence.csv')
cols=['#365d94','#bf7438','#197a69'];nc=[.43,.65,.8];labels=[f'{a[(a.ncentral==n)&(a.name.str.contains("_T"))].iloc[0].M_sun:.3f} $M_\\odot$' for n in nc]
def save(fig,name):
 fig.tight_layout();fig.savefig(R/(name+'.pdf'));fig.savefig(R/(name+'.png'),dpi=180);plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(10,3.65));midx=seq.M.idxmax();ax[0].plot(seq.R[:midx+1],seq.M[:midx+1],label='ascending mass');ax[0].plot(seq.R[midx:],seq.M[midx:],'--',label='beyond mass maximum');ax[0].scatter(seq.R.iloc[midx],seq.M.iloc[midx],marker='x',label='sampled maximum');
for n,l,co in zip(nc,labels,cols):
 r=a[(a.ncentral==n)&(a.name.str.endswith('T09'))].iloc[0];ax[0].scatter(r.R_km,r.M_sun,color=co,label=l,zorder=4)
ax[0].set(xlabel='Circumferential radius (km)',ylabel='Gravitational mass ($M_\\odot$)');ax[0].legend(loc='lower right',fontsize=8);ax[1].plot(seq.nc,seq.du_e,label='electron',color=cols[0]);ax[1].plot(seq.nc,seq.du_mu,label='muon',color=cols[1]);ax[1].axhline(0,color='black',lw=.8);ax[1].set(xlabel='$n_c$ (fm$^{-3}$)',ylabel='Central DU momentum margin (MeV/c)');ax[1].legend();save(fig,'mass_radius')
fig,ax=plt.subplots(1,2,figsize=(10,3.65));mask=p.n>=.08
ax[0].plot(p.r[mask],p.xe[mask],label='$x_e$');ax[0].plot(p.r[mask],p.xmu[mask],label='$x_\\mu$');ax[0].plot(p.r[mask],p.xe[mask]+p.xmu[mask],label='$x_p$',ls='--');ax[0].set(xlabel='Radius (km)',ylabel='Equilibrium fraction');ax[0].legend();ax[1].plot(p.r[mask],(p.Kf[mask]-p.Ke[mask]),label='$K_f-K_{eq}$');ax[1].plot(p.r[mask],p.weight1[mask],label='fast spectral weight');ax[1].plot(p.r[mask],p.weight2[mask],label='slow spectral weight');ax[1].set(xlabel='Radius (km)',ylabel='Stiffness (MeV/fm$^3$)');ax[1].legend();save(fig,'composition_moduli')
fig,ax=plt.subplots(1,2,figsize=(10,3.65));
for k in [0,1]:
 for n,l,co in zip(nc,labels,cols):
  v=a[(a.ncentral==n)&a.name.str.contains('_T')&(a['mode']==k)].sort_values('Tinf');ax[k].loglog(v.Tinf,v.damp_Hz,'o-',ms=3,label=l,color=co)
 ax[k].axvspan(.4,2,alpha=.09,color='grey',label='warm extrapolation' if k==0 else None);ax[k].set(xlabel='$k_B T_\\infty$ (MeV)',ylabel='Im $f$ (Hz)',title=['Fundamental radial','First radial overtone'][k]);ax[k].legend(loc='lower right',fontsize=8)
save(fig,'temperature_damping')
fig,ax=plt.subplots(1,2,figsize=(10,3.65));
for k in [0,1]:
 for n,l,co in zip(nc,labels,cols):
  v=c[(c.ncentral==n)&c.name.str.contains('_T')&(c['mode']==k)];b=v[v.branch==2].sort_values('Tinf');eq=v[v.branch==0].iloc[0].f_kHz;fr=v[v.branch==1].iloc[0].f_kHz;ax[k].semilogx(b.Tinf,(b.f_kHz-eq)/(fr-eq),'o-',ms=3,color=co,label=l)
 ax[k].axhline(0,lw=.8,color='black',ls=':');ax[k].axhline(1,lw=.8,color='black',ls=':');ax[k].set(xlabel='$k_B T_\\infty$ (MeV)',ylabel='$(\\mathrm{Re} f-f_{eq})/(f_f-f_{eq})$',title=['Fundamental','First overtone'][k]);ax[k].legend()
save(fig,'dynamic_frequency')
fig,ax=plt.subplots(1,2,figsize=(10,3.65));ls=pd.read_csv(R/'loss_profile.csv');bin_edges=np.linspace(0,p.r.max()+.03,61);db=np.digitize(ls.r,bin_edges)-1;names=['DUe','DUmu','MUe','MUmu'];bc=(bin_edges[1:]+bin_edges[:-1])/2;colors=['#365d94','#197a69','#ba793a','#8971a6'];
for name,co in zip(names,colors):
 v=np.bincount(db,weights=ls[name],minlength=60)[:60];ax[0].plot(bc,v/np.diff(bin_edges),label=name,color=co)
ax[0].set(xlabel='Radius (km)',ylabel='Relative quadrature loss / km',title='Real-frequency channel work');ax[0].legend();
for k,ls0 in [(0,'-'),(1,'--')]:
 z=pd.read_csv(R/f'grid512_mode{k}.csv');x=z.xi_real.to_numpy()+1j*z.xi_imag.to_numpy();x=x/(x[np.argmax(abs(x))]);ax[1].plot(z.r,x.real,ls0,label=f'mode {k} Re');ax[1].plot(z.r,x.imag,ls0,label=f'mode {k} Im',alpha=.7)
ax[1].set(xlabel='Radius (km)',ylabel='Radial displacement (normalised)',title='Complex eigenfunctions');ax[1].legend();save(fig,'channel_work_modes')
fig,ax=plt.subplots(1,2,figsize=(10,3.65));
for k,co in zip([0,1],cols):
 v=a[(a['mode']==k)&a.name.str.startswith('grid')].sort_values('N');ref=v.iloc[-1];v=v.iloc[:-1];ax[0].loglog(v.N,np.abs(v.f_kHz-ref.f_kHz)/ref.f_kHz,'o-',label=f'mode {k}',color=co);ax[1].loglog(v.N,np.abs(v.damp_Hz-ref.damp_Hz)/ref.damp_Hz,'o-',label=f'mode {k}',color=co)
for ax0,y in zip(ax,['Relative frequency change','Relative damping change']):ax0.set(xlabel='Nominal radial resolution',ylabel=y);ax0.legend();
save(fig,'convergence')
fig,ax=plt.subplots(1,2,figsize=(10,3.65));base=a[(a.name=='grid512')&(a['mode']==0)].iloc[0];th=a[(a['mode']==0)&a.name.str.startswith('threshold_0.8_0.9')];values=[base.damp_Hz]+[float(th[th.width==w].damp_Hz.iloc[0]) for w in [-5,1,3]];ax[0].bar(['sharp','cut 5T','smooth T','smooth 3T'],values);ax[0].set(ylabel='Im $f_0$ (Hz)',title='Threshold diagnostic at 0.9 MeV');ax[0].tick_params(axis='x',labelrotation=18)
m=a[(a['mode']==0)&a.name.str.startswith('matchedmass')];ax[1].bar([f'{x.soft:.1f}, {x.gamma:.1f}' for _,x in m.iterrows()],m.damp_Hz);ax[1].set_yscale('log');ax[1].set(xlabel='HHJ softness, symmetry exponent',ylabel='Im $f_0$ (Hz)',title='Fixed gravitational mass 1.8 $M_\\odot$');save(fig,'physical_sensitivity')
fig,ax=plt.subplots(1,2,figsize=(10,3.65));
for k,co in zip([0,1],cols):
 v=a[(a['mode']==k)&a.name.str.startswith('factor')].sort_values('rate_scale');v=v[v.rate_scale>0];v=pd.concat([v,a[(a.name=='grid512')&(a['mode']==k)]]).sort_values('rate_scale');ax[0].loglog(v.rate_scale,v.damp_Hz,'o-',label=f'mode {k}',color=co);ax[1].semilogx(v.rate_scale,v.f_kHz,'o-',label=f'mode {k}',color=co)
ax[0].set(xlabel='Common reaction-rate multiplier',ylabel='Im $f$ (Hz)');ax[1].set(xlabel='Common reaction-rate multiplier',ylabel='Re $f$ (kHz)');ax[0].legend();ax[1].legend();save(fig,'rate_scale')
print('8 figure pairs produced')
