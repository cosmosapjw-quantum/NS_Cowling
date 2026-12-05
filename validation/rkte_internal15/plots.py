import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
out=Path('../report/figures');out.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.22,'legend.fontsize':8,'savefig.bbox':'tight'})
def read(p):return json.load(open(p))
def save(fig,name):
 fig.tight_layout()
 for ext in ['pdf','png']:fig.savefig(out/(name+'.'+ext),dpi=170)
 plt.close(fig)
ra=read('radial_results.json');base=read('force_results.json')
ref=[read('N16_M8_full_force_summary.json'),read('N64_M4_full_force_summary.json')]
res=base+ref;mov=read('moving_cells.json');stars=read('stellar_results.json')
fig,ax=plt.subplots(1,2,figsize=(10,3.65))
for r in stars:
 if r['N']==129:
  ax[0].plot([q['R'] for q in r['sequence']],[q['M'] for q in r['sequence']],'-o',ms=3,label=r['tag'].split('_')[0])
  ax[0].scatter(r['star']['R'],r['star']['M'],s=45,marker='D')
ax[0].set(xlabel='Radius [km]',ylabel=r'Mass [$M_\odot$]');ax[0].legend()
p=np.load('npemu_129.npz')['profile'];ax[1].plot(p[:,1],p[:,3],label='Baryon density');ax[1].set(xlabel='Radius [km]',ylabel=r'$n_B$ [fm$^{-3}$]')
b=ax[1].twinx();q=np.array(ra['runs'][-1]['shape']);b.plot(q[:,0],q[:,1],'--',color='C1',label=r'Normalized proper $\beta$');b.set_ylabel('Velocity eigenfunction');b.grid(False)
ax[1].legend(loc='upper left');b.legend(loc='lower right');save(fig,'01_structure_modes')
fig,ax=plt.subplots(1,2,figsize=(10,3.6))
a=ra['runs']
for k in range(4):
 ax[0].plot([v['N'] for v in a],[v['f'][k]/1000 for v in a],'-o',label=f'Mode {k}')
ax[0].set(xlabel='Mechanical FE elements',ylabel='Frequency [kHz]');ax[0].legend()
labels=['16×4','32×4','16×8','64×4'];xx=np.arange(4)
l=np.array([v['static_energy'] for v in res])/1e55;ax[1].bar(xx,l)
ax[1].set(xticks=xx,xticklabels=labels,ylabel=r'$L_\infty$ [$10^{55}$ MeV/s]',xlabel='Radial × angle cells');save(fig,'02_convergence')
fig,ax=plt.subplots(1,2,figsize=(10,3.65))
for name in ['N16_M4_full','N32_M4_full','N64_M4_full','N16_M8_full']:
 z=np.load(name+'_force.npz');q=z['force'].sum(0);rad=z['stress'].sum(0);lab=name.replace('_full','').replace('_',' ')
 ax[0].plot(z['r'],q[:,0],label=lab);ax[1].plot(z['r'],q[:,1],label=lab)
ax[0].axhline(0,color='.5');ax[1].axhline(0,color='.5')
for a0,y in zip(ax,[r'$Q_\nu$',r'$P_\nu$']):
 a0.set(xlabel='Radius [km]',ylabel=y+' [MeV fm$^{-3}$ s$^{-1}$]');a0.legend()
save(fig,'03_four_force')
fig,ax=plt.subplots(1,2,figsize=(10,3.65))
for v in base:
 a=np.array(v['curves']);lab=v['name'].replace('_full','').replace('_',' ')
 ax[0].loglog(a[:,0],a[:,1],label=lab+' retarded');ax[0].loglog(a[:,0],a[:,3],ls='--',label=lab+' fixed')
 ax[1].semilogx(a[:,0],a[:,2],label=lab)
for a0 in ax:a0.axvline(base[0]['frequency'],ls=':',color='.4');a0.set_xlabel('Frequency at infinity [Hz]');a0.legend()
ax[0].set_ylabel(r'$\Re Z$ [s$^{-1}$]');ax[1].set_ylabel(r'$\Im Z$ [s$^{-1}$]');save(fig,'04_impedance')
fig,ax=plt.subplots(1,2,figsize=(10,3.65))
xx=np.arange(4);a=np.array([v['retarded'][0] for v in res]);b=np.array([v['fixed'][0] for v in res])
ax[0].bar(xx-.18,b,.36,label='Fixed radiation');ax[0].bar(xx+.18,a,.36,label='Retarded radiation')
ax[0].set(xticks=xx,xticklabels=labels,yscale='log',ylabel=r'$\Re Z(i\omega_0)$ [s$^{-1}$]');ax[0].legend()
for v in [base[1],ref[0]]:
 q=v['local']; lab=v['name'].replace('_full','')
 ax[1].scatter([x['n'] for x in q],[x['ratio'] for x in q],label=lab)
ax[1].set(xlabel=r'$n_B$ [fm$^{-3}$]',ylabel='Local closed-cell Re drag / fixed bath',yscale='log');ax[1].legend();save(fig,'05_entrainment')
fig,ax=plt.subplots(1,2,figsize=(10,3.65))
for v in mov:
 q=v['records'];t=np.r_[0,[x['t']*1e6 for x in q]];lab=v['name'].replace('moving_cell_','cell ').replace('_K',' / steps ')
 ax[0].plot(t,np.r_[0,[(x['beta']-v['initial']['beta'])*1e10 for x in q]],'-o',ms=3,label=lab)
 ax[1].plot(t,np.r_[0,[x['entropy_increment']*1e8 for x in q]],'-o',ms=3,label=lab)
ax[0].set(xlabel=r'Lab time [$\mu$s]',ylabel=r'$\Delta\beta$ [$10^{-10}$]')
ax[1].set(xlabel=r'Lab time [$\mu$s]',ylabel=r'Total entropy increment [$10^{-8} k_B/$fm$^3$]')
for a0 in ax:a0.legend()
save(fig,'06_moving_cell')
