import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
from compose_eos.rkte_spectral_urca import phase_density
out=Path('../report/figures');out.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.22,'figure.dpi':150,'legend.fontsize':9,'savefig.bbox':'tight'})
def read(p):return json.load(open(p))
def save(fig,name):
 fig.tight_layout()
 for ext in ['pdf','png']:fig.savefig(out/(name+'.'+ext))
 plt.close(fig)
s=read('campaign.json');r=read('ray_campaign.json');c=read('cell_nc_results.json');cross=read('crosschecks.json')
# Model ablation on identical finite-volume grid.
fig,ax=plt.subplots(1,2,figsize=(10,3.7))
z=np.load('N16_E3_A16_O20.npz');E=z['E']
for name,lab in [('DU','DU only'),('DU_MU','DU + MU'),('iso','+ NC isotropic'),('matched','+ NC moment-matched')]:
 a=np.load('N16_E3_A16_O20_M4_'+name+'.npz');v=np.sum(a['F'],axis=0)*E
 ax[0].semilogy(E,np.where(v>0,v,np.nan),marker='.',label=lab)
 ax[1].bar(lab, next(q['total_energy'] for q in s if q['N']==16 and q['case']==name)/1e55)
ax[0].set(xlabel=r'$E_\infty$ [MeV]',ylabel='Spectral energy luminosity [s$^{-1}$]',ylim=(1e43,1e55),xlim=(0,32));ax[0].legend()
ax[1].set(ylabel=r'$L_\infty$ [$10^{55}$ MeV/s]');ax[1].tick_params(axis='x',rotation=22);save(fig,'01_ablation')
fig,ax=plt.subplots(1,2,figsize=(10,3.7))
for label,rr in [('FV isotropic',[q for q in s if q['case']=='iso']),('FV matched',[q for q in s if q['case']=='matched' and q['EO']==3 and q['nmu']==4])]:
 ax[0].plot([q['N'] for q in rr],[q['total_energy']/1e55 for q in rr],'-o',label=label)
v=[q for q in r if q['case']=='iso' and q['order']==6 and '_E3_' in q['tag']]
ax[0].plot([int(q['tag'].split('_')[0][1:]) for q in v],[q['total_energy']/1e55 for q in v],'-s',label='Ray isotropic')
ax[0].set(xlabel='Radial shells',ylabel=r'$L_\infty$ [$10^{55}$ MeV/s]',xscale='log');ax[0].set_xticks([16,32,64,128],labels=['16','32','64','128']);ax[0].legend()
ax[1].loglog([64,128,256],[.025526995247965645,.012414447306822174,.006080861564474405],'-o',label='FV vs exact sphere')
ax[1].loglog([64,128,256],[.025526995247965645,.025526995247965645/2,.025526995247965645/4],'--',label=r'$N^{-1}$ guide')
ax[1].axhline(.02,ls=':',color='0.35',label='2% test threshold')
ax[1].set(xlabel='Radial shells (angular cells N/8)',ylabel='Relative luminosity error');ax[1].legend();save(fig,'02_convergence')
fig,ax=plt.subplots(1,2,figsize=(10,3.7))
z=np.load('N32_E3_A16_O20.npz');a=np.load('N32_E3_A16_O20_M4_matched.npz')
nb=4*np.pi*1e54*z['V']*z['alpha']**3*z['n'];q=[]
for key in ['ccdu','ccmu','sc']:
 q.append(-np.sum(a[key]*z['E'][None,None,:],axis=(0,2))/(nb*z['alpha']))
for v,lab in zip(q,['Direct Urca','Modified Urca','NC scattering']):ax[0].plot(z['r'],v,label=lab)
ax[0].plot(z['r'],np.sum(q,axis=0),color='k',lw=2,label='Net material source')
ax[0].axhline(0,color='.4');ax[0].set(xlabel='r [km]',ylabel=r'$de_m/dt_\infty$ [MeV/baryon/s]');ax[0].legend()
for sp,lab in enumerate([r'$\bar\nu_e$',r'$\nu_e$',r'$\bar\nu_\mu$',r'$\nu_\mu$']):
 f=a['f'][sp];av=f.mean(-1);idx=np.argmin(abs(z['E']-3.8));ax[1].plot(z['r'],av[:,idx],label=lab)
ax[1].plot(z['r'],1/(1+np.exp(z['E'][idx]/(z['T']*z['alpha']))),'k--',label='Local FD')
ax[1].set(xlabel='r [km]',ylabel=r'Angle mean $f(E_\infty\simeq 3.8\,\mathrm{MeV})$');ax[1].legend();save(fig,'03_material_source')
fig,ax=plt.subplots(1,2,figsize=(10,3.7))
for N,K in [(16,2),(16,4),(16,8),(32,4)]:
 a=read(f'transient_N{N}_K{K}.json');v=np.load(f'transient_N{N}_K{K}.npz')
 tag=f'N={N}, steps={K}';ax[0].plot([0]+[x['t']*1e3 for x in a],[0]+[x['escape_E']/1e53 for x in a],'-o',ms=3,label=tag)
 ax[1].plot(v['r'],(v['states'][-1,:,2]-v['T0'])*1000,label=tag)
ax[0].set(xlabel='Time at infinity [ms]',ylabel=r'Escaped energy [$10^{53}$ MeV]');ax[0].legend();ax[1].axhline(0,color='.4');ax[1].set(xlabel='r [km]',ylabel=r'$\Delta(k_BT)$ [keV], 40 ms');ax[1].legend();save(fig,'04_transient')
fig,ax=plt.subplots(1,2,figsize=(10,3.7))
for i,rec in enumerate(c):
 scale=cross['memory'][i]['A_CC_NC']/cross['memory'][i]['A_CC']
 for v in rec['curves']:
  arr=np.array(v['curve']);arr=arr[arr[:,0]==0.]
  ax[i].loglog(arr[:,1],arr[:,2]*(scale if v['key']=='CC_NC' else 1),label=v['key'].replace('_',' + '))
 ax[i].axvline(2526.4/cross['memory'][i]['lapse'],ls=':',color='.4',label='Redshifted reference')
 ax[i].set(xlabel='Proper frequency [Hz]',ylabel=r'$\|\widehat G\|_2/\|A_{CC}\|_2$',title=rf'$n={rec["n"]:.3f}$ fm$^{{-3}}$');ax[i].legend()
save(fig,'05_memory')
fig,ax=plt.subplots(1,2,figsize=(10,3.7));E=z['E'];i=0
K=z['K'][i];g=z['g'][i]
m=ax[0].pcolormesh(E,E,np.log10(np.maximum(K,1e-30)),shading='nearest',vmin=-4,vmax=8,cmap='viridis');fig.colorbar(m,ax=ax[0],label=r'$\log_{10} K_{ij}$ [s$^{-1}$]')
m=ax[1].pcolormesh(E,E,g,shading='nearest',vmin=-1,vmax=1,cmap='coolwarm');fig.colorbar(m,ax=ax[1],label=r'$\langle\cos\theta\rangle$')
for a0 in ax:a0.set(xlabel='Outgoing $E_\infty$ [MeV]',ylabel='Incoming $E_\infty$ [MeV]',xlim=(0,32),ylim=(0,32))
save(fig,'06_kernel')
