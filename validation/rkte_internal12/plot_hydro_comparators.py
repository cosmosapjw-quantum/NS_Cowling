"""Plot existing hydro-bulk-1D comparator outputs; no solver is executed.

Inputs: results.json, grid_comparison.json, two response.npz files, and four
evolution.log files under ../results/hydro_bridge. All numerical experiments
are inherited unchanged; only the explicitly defined comparison post-processing is repeated.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--data',type=Path,required=True)
parser.add_argument('--output',type=Path,default=Path('hydro_figures'))
args=parser.parse_args()
ROOT=args.output
ROOT.mkdir(parents=True,exist_ok=True)
DATA=args.data
BLUE='#17669c'
ORANGE='#c45c24'
GRAY='#778895'
INK='#203848'
plt.rcParams.update({
    'font.family':'DejaVu Sans','font.size':10.5,'axes.titlesize':12,
    'axes.labelsize':11,'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#9aa6af','axes.labelcolor':INK,'text.color':INK,
    'xtick.color':INK,'ytick.color':INK,'legend.frameon':False,
    'pdf.fonttype':42,'savefig.bbox':'tight','savefig.facecolor':'white',
})


def save_pair(fig,name):
    fig.savefig(ROOT/(name+'.pdf'))
    fig.savefig(ROOT/(name+'.png'),dpi=220)
    plt.close(fig)


def transfer_figure(summary):
    q=np.load(DATA/'probe_3/response.npz')
    w=q['omega_s']; strength=q['A'].sum()
    exact=q['exact']/strength; single=q['one_stress']/strength
    row=next(x for x in summary['constitutive'] if x['species']==3)
    control=next(x for x in summary['constitutive'] if x['species']==2)
    fig=plt.figure(figsize=(10.8,7.65))
    gs=fig.add_gridspec(2,2,left=.09,right=.98,bottom=.15,top=.84,
                        height_ratios=[1,1.02],hspace=.37,wspace=.23)
    ax_re=fig.add_subplot(gs[0,0]); ax_im=fig.add_subplot(gs[0,1]); ax_d=fig.add_subplot(gs[1,:])
    fig.suptitle('Distinct relaxation times survive viscosity matching',
                 x=.09,y=.977,ha='left',fontsize=16,fontweight='bold')
    fig.text(.09,.925,'Published toy EOS (independent of SFHo)  |  '+
             r'$\rho=2\rho_n$, $s=0.04$, $k_BT=0.7193$ MeV',fontsize=10.5)
    fig.text(.09,.884,
             r'$\lambda_e=595.945\ \mathrm{s}^{-1}$    '+
             r'$\lambda_\mu=145.280\ \mathrm{s}^{-1}$    '+
             r'$\lambda_{\mathrm{MC}}=370.612\ \mathrm{s}^{-1}$',fontsize=10,color=GRAY)
    for ax,fun,label,title in [(ax_re,np.real,r'$\mathrm{Re}\,H(i\omega)/(A_e+A_\mu)$','(a) Storage response'),
                               (ax_im,np.imag,r'$\mathrm{Im}\,H(i\omega)/(A_e+A_\mu)$','(b) Loss response')]:
        ax.semilogx(w,fun(exact),color=BLUE,lw=2.4,label='Two internal fractions')
        ax.semilogx(w,fun(single),color=ORANGE,lw=2.1,ls=(0,(5,2.3)),label='One stress, viscosity matched')
        ax.set(xlabel=r'Angular frequency $\omega$ [rad s$^{-1}$]',ylabel=label)
        ax.set_title(title,loc='left',pad=10)
        ax.grid(color='#dbe1e6',alpha=.75,which='major')
        ax.set_xlim(w[0],w[-1])
        ax.set_ylim(bottom=0)
    ax_re.legend(fontsize=9,loc='upper left')
    ax_re.set_ylim(0,1.04);ax_im.set_ylim(0,.52)
    discrepancy=100*abs(exact-single)
    ax_d.semilogx(w,discrepancy,color=BLUE,lw=2.5)
    ax_d.fill_between(w,0,discrepancy,color=BLUE,alpha=.09)
    peak=int(np.argmax(discrepancy))
    ax_d.scatter([w[peak]],[discrepancy[peak]],s=38,color=ORANGE,zorder=4)
    ax_d.annotate(f"{100*row['max_difference_over_total_strength']:.2f}% at "
                  f"{row['peak_angular_frequency_s']:.1f} rad/s",
                  xy=(w[peak],discrepancy[peak]),xytext=(.64,.85),
                  textcoords='axes fraction',fontsize=10.5,color=ORANGE,
                  arrowprops={'arrowstyle':'-','color':ORANGE,'lw':.9},
                  bbox={'facecolor':'white','edgecolor':'none','alpha':.85,'pad':2})
    ax_d.set_title('(c) Finite-frequency discrepancy',loc='left',pad=10)
    ax_d.set(xlabel=r'Angular frequency $\omega$ [rad s$^{-1}$]',
             ylabel=r'$100\,|H_2-H_1|/(A_e+A_\mu)$ [%]',xlim=(w[0],w[-1]),ylim=(0,15.5))
    ax_d.yaxis.set_major_locator(MultipleLocator(5))
    ax_d.grid(color='#dbe1e6',alpha=.75,which='major')
    ax_d.text(.02,.91,'Matched static viscosity and instantaneous strength',
              transform=ax_d.transAxes,fontsize=9.5,va='top')
    fig.text(.09,.028,'Compiled source functions; 1001 stored frequencies. '
             'One-fraction control: maximum normalized difference '+
             f"{control['max_difference_over_total_strength']:.2e}.",fontsize=9,color=GRAY)
    save_pair(fig,'01_two_fraction_transfer')


def verify_grid_comparison(summary,previous):
    """Requested reproducible post-processing; no evolution is executed.

    Normalize each curve by its own first central density, interpolate linearly
    onto 2001 equally spaced times on [0,0.004] seconds, then take max abs
    difference. The old summary values are retained for comparison.
    """
    sec=summary['constitutive'][0]['seconds_to_code']
    common=np.linspace(0.,.004,2001)
    curves={}
    for fluid in ('mf','mc'):
        for n in (128,256):
            a=np.loadtxt(DATA/f'{fluid}_n{n}/evolution.log')
            t=a[:,0]/sec
            if not (np.isfinite(a).all() and np.all(np.diff(t)>0)
                    and t[0]<=0 and t[-1]>=.004):
                raise ValueError(f'Invalid stored trajectory {fluid} N={n}')
            curves[fluid,n]=np.interp(common,t,a[:,1]/a[0,1])
    pair_map={'model_diff_n128':(('mf',128),('mc',128)),
              'model_diff_n256':(('mf',256),('mc',256)),
              'grid_diff_mf':(('mf',128),('mf',256)),
              'grid_diff_mc':(('mc',128),('mc',256))}
    results={}
    peak_times={}
    for key,(a,b) in pair_map.items():
        delta=np.abs(curves[a]-curves[b]);i=int(np.argmax(delta))
        results[key]=float(delta[i]);peak_times[key]=float(common[i])
    record={**results,'definition':'max_j |r_a(t_j)-r_b(t_j)|, r_i(t)=rho_c_i(t)/rho_c_i(0)',
            'time_grid_s':{'start':0.,'stop':.004,'points':2001,'spacing':.004/2000},
            'interpolation':'numpy.interp; linear in time; no extrapolation',
            'peak_time_s':peak_times,'previous_record':previous,
            'new_minus_previous':{k:results[k]-previous[k] for k in results},
            'scope':'post-processing of four existing logs, not a continuum error estimate or new evolution'}
    (ROOT/'grid_comparison_verified.json').write_text(json.dumps(record,indent=2)+'\n')
    return results


def star_figure(summary,comparison):
    sec=summary['constitutive'][0]['seconds_to_code']
    curves={}
    for fluid in ('mf','mc'):
        for n in (128,256):
            a=np.loadtxt(DATA/f'{fluid}_n{n}/evolution.log')
            curves[(fluid,n)]=(1e3*a[:,0]/sec,100*(a[:,1]/a[0,1]-1))
    fig=plt.figure(figsize=(10.8,7.75))
    gs=fig.add_gridspec(2,1,left=.12,right=.98,bottom=.16,top=.845,
                        height_ratios=[1.18,1],hspace=.40)
    ax=fig.add_subplot(gs[0]);bar=fig.add_subplot(gs[1])
    fig.suptitle('The present grids do not resolve the intermodel effect',
                 x=.12,y=.978,ha='left',fontsize=15.7,fontweight='bold')
    fig.text(.12,.926,'Published toy EOS (independent of SFHo)  |  4 ms spherical stellar replay',fontsize=10.5)
    fig.text(.12,.886,'MF: three-species multicomponent fluid     MC: one-stress Maxwell–Cattaneo',
             fontsize=10,color=GRAY)
    for fluid,n,color,style in [('mf',128,BLUE,(0,(4,2.5))),('mc',128,ORANGE,(0,(4,2.5))),
                                ('mf',256,BLUE,'-'),('mc',256,ORANGE,'-')]:
        t,y=curves[(fluid,n)]
        ax.plot(t,y,c=color,ls=style,lw=1.65 if n==128 else 2.0,
                alpha=.70 if n==128 else 1,label=f'{fluid.upper()}, N={n}')
    ax.set_title('(a) Central-density trajectories',loc='left',pad=10)
    ax.set(xlim=(0,4),xlabel='Time [ms]',ylabel=r'$100\,[\rho_c(t)/\rho_c(0)-1]$ [%]')
    ax.axhline(0,color=GRAY,lw=.6,zorder=0)
    ax.grid(color='#dbe1e6',alpha=.75)
    ax.legend(ncol=2,fontsize=9.5,loc='upper right')
    vals=np.array([comparison[k] for k in ('grid_diff_mf','grid_diff_mc','model_diff_n256','model_diff_n128')])*100
    labels=['MF: grid change 128 → 256','MC: grid change 128 → 256',
            'MF vs MC: N=256','MF vs MC: N=128']
    colors=[GRAY,GRAY,ORANGE,ORANGE]
    ypos=np.arange(len(vals))
    bar.barh(ypos,vals,color=colors,height=.55)
    bar.set_yticks(ypos,labels,fontsize=9.5)
    bar.invert_yaxis()
    bar.set_xlim(0,2.0)
    for i,v in enumerate(vals):
        bar.text(v+.035,i,f'{v:.4f}%',va='center',fontsize=10,color=INK)
    bar.set_title('(b) Reproduced comparison: grid changes dominate',loc='left',pad=10)
    bar.set_xlabel('Maximum difference of normalized central density [%]')
    bar.xaxis.set_major_locator(MultipleLocator(.5))
    bar.grid(axis='x',color='#dbe1e6',alpha=.75)
    bar.set_axisbelow(True)
    fig.text(.12,.05,'Each curve is normalized by its own initial density; bars use linear interpolation '
             'onto 2001 common times over 0–4 ms.',fontsize=9,color=GRAY)
    fig.text(.12,.023,'Grid changes are much larger than the MF–MC difference. '
             'These two resolutions do not provide a continuum error bound.',fontsize=9,color=GRAY)
    save_pair(fig,'02_stellar_grid_limit')


def main():
    summary=json.loads((DATA/'results.json').read_text())
    previous=json.loads((DATA/'grid_comparison.json').read_text())
    comparison=verify_grid_comparison(summary,previous)
    transfer_figure(summary)
    star_figure(summary,comparison)
    inputs=[DATA/'results.json',DATA/'grid_comparison.json',
            DATA/'probe_2/response.npz',DATA/'probe_3/response.npz']
    inputs.extend(sorted(DATA.glob('*_n*/evolution.log')))
    manifest={'scope':'Figures and explicit comparison post-processing of existing outputs; no solver or new physics run.',
              'source_commit':summary['source_commit'],
              'input_sha256':{str(p.relative_to(DATA)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
              'figure_paths':['01_two_fraction_transfer.png','01_two_fraction_transfer.pdf',
                              '02_stellar_grid_limit.png','02_stellar_grid_limit.pdf'],
              'grid_comparison_reproduced':comparison}
    (ROOT/'figure_provenance.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({'figures':manifest['figure_paths'],'scope':manifest['scope']}))


if __name__=='__main__':main()
