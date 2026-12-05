"""Regenerate the D diagnostics from retarded_results.json."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--results',type=Path,required=True)
parser.add_argument('--output',type=Path,default=Path('memory_figures'))
args=parser.parse_args()
ROOT=args.output
ROOT.mkdir(parents=True,exist_ok=True)
data=json.loads(args.results.read_text())
plt.rcParams.update({'font.size':10,'axes.spines.top':False,
                     'axes.spines.right':False,'savefig.bbox':'tight','pdf.fonttype':42})
fig,axes=plt.subplots(1,2,figsize=(10.4,3.9),layout='constrained')
for row,color in zip(data['blocks']['snapshots'],['#235789','#d97926','#42865a']):
    rates=np.array([x['rate'] for x in row['rate_scan']])
    errors=np.array([abs(x['real_error'][0]) for x in row['rate_scan']])
    axes[0].loglog(rates,errors,'o-',c=color,label=f"{row['time_s']*1e3:.0f} ms")
    axes[0].loglog(rates,errors[-1]*(rates/rates[-1])**3,'--',c=color,alpha=.45)
    axes[1].plot(row['time_s']*1e3,row['memory_stiffness_norm'],'o',c=color)
    axes[1].plot(row['time_s']*1e3,row['leading_remainder_norm'],'s',c=color)
axes[0].set(xlabel='Reaction scaling ε',ylabel='|Re z − ε a| [s⁻¹]',
            title='Fundamental mode: cubic damping error')
axes[0].legend(frameon=False)
axes[0].grid(alpha=.2,which='both')
axes[1].set(xlabel='Frozen snapshot time [ms]',ylabel='Relative mechanical stiffness norm',
            yscale='log',title='Exact memory and first-term remainder')
axes[1].plot([],[],'o',c='0.3',label='Exact memory')
axes[1].plot([],[],'s',c='0.3',label='Leading-term remainder')
axes[1].legend(frameon=False)
axes[1].grid(alpha=.2,which='both')
fig.savefig(ROOT/'D_retarded_diagnostics.pdf')
fig.savefig(ROOT/'D_retarded_diagnostics.png',dpi=190)
