from pathlib import Path
import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from certify_continuum import load_data,potential
P=Path(__file__).resolve().parent
C=json.loads((P/'certificate.json').read_text());R=json.loads((P/'explore.json').read_text())
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140,'savefig.dpi':200})
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--output',type=Path,default=Path('material_figures'))
args=parser.parse_args()
F=args.output;F.mkdir(parents=True,exist_ok=True)
fig,axs=plt.subplots(1,3,figsize=(14,4),layout='constrained')
names=['Viscosity only','Single loss datum','Continuum dual'];v=[8.60837892341175,3.149163983041213,float(C['continuum_upper_Pa'][1])]
axs[0].bar(names,v,color=['#c3ced7','#7895b2','#155c77']);axs[0].set_ylabel(r'Upper bound on $G(1000\,s)$ [Pa]');axs[0].tick_params(axis='x',rotation=15)
for i,x in enumerate(v):axs[0].text(i,x+.15,f'{x:.6f}',ha='center',fontsize=9)
low=float(C['regular_witness_Pa'][0]);up=v[-1];axs[1].hlines(0,low,up,color='#155c77',lw=5);axs[1].scatter([low,up],[0,0],color=['#b44c43','#155c77'],s=45,zorder=5);axs[1].set_yticks([]);axs[1].set_xlabel(r'$\sup G(1000\,s)$ [Pa]');axs[1].set_title('Feasible witness to certified upper');axs[1].ticklabel_format(axis='x',style='plain',useOffset=False);axs[1].set_xticks([1.82456,1.82458,1.82460]);axs[1].text((low+up)/2,.015,r'$4.697\times10^{-5}\,$Pa',ha='center')
L=np.geomspace(.412,.430,500);h=potential(L,np.array(R['dual']));axs[2].plot(L,1e6*h,label='Raw grid dual');axs[2].plot(L,1e6*(h+float(C['delta_dimensionless'])),label='Certified repaired dual');axs[2].axhline(0,color='k',lw=.7);axs[2].set_xlabel(r'Rate $\lambda$ [s$^{-1}$]');axs[2].set_ylabel('Dimensionless residual × $10^6$');axs[2].legend(fontsize=8)
fig.savefig(F/'continuum_certificate.pdf');fig.savefig(F/'continuum_certificate.png');plt.close(fig)
dat,w,gp,gpp,lo,hi=load_data();support=np.array(C['witness_support_lambda_normalized_viscosity'],float);lam,z=support.T
predp=hi*np.sum(z[None,:]*lam[None,:]*w[:,None]**2/(lam[None,:]**2+w[:,None]**2),axis=1)
predl=hi*np.sum(z[None,:]*w[:,None]*lam[None,:]**2/(lam[None,:]**2+w[:,None]**2),axis=1)
fig,axs=plt.subplots(1,2,figsize=(10,4),layout='constrained')
axs[0].errorbar(w,gp,yerr=.02*gp,fmt='o',ms=3,label=r'$G^\prime$ data');axs[0].errorbar(w,gpp,yerr=.02*gpp,fmt='s',ms=3,label=r'$G^{\prime\prime}$ data');axs[0].plot(w,predp,color='#155c77',alpha=.75);axs[0].plot(w,predl,color='#b44c43',alpha=.75);axs[0].set(xscale='log',yscale='log',xlabel=r'$\omega$ [rad s$^{-1}$]',ylabel='Modulus [Pa]',title='Actual 23 °C sweep and feasible witness');axs[0].legend()
axs[1].stem(lam,z*hi,basefmt=' ');axs[1].set(xscale='log',xlabel=r'$\lambda$ [s$^{-1}$]',ylabel='Atomic viscosity [Pa s]',title='One admissible finite witness',ylim=(0,6100));axs[1].text(.04,.95,'The spectrum is not an inferred unique material model.',transform=axs[1].transAxes,va='top',fontsize=8)
fig.savefig(F/'material_witness.pdf');fig.savefig(F/'material_witness.png');plt.close(fig)
print('Saved four plot files in',F)
