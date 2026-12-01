"""Pinned upstream multi-lepton/one-stress comparator for the RKTE D route.

This runs Camelio's actual C constitutive functions and optionally its radial
solver. It uses the published model EOS, not the SFHo/Internal11 star.
Run: python run_hydro_bulk_bridge.py --evolve
"""
from __future__ import annotations
from pathlib import Path
import argparse, hashlib, json, re, shutil, subprocess, time
import numpy as np

ROOT = Path(__file__).resolve().parent
VENDOR = ROOT / 'external/hydro_bulk_1d'
COMMIT = '3ad939d99656025fb878c8f2da44d9d2dc2365ff'
SEC = 2.99792458e10**3 / (6.67430e-8 * 1.98847e33)

def patch_define(text, name, value):
    out, n = re.subn(r'^#define\s+' + re.escape(name) + r'\s+.*$',
                     '#define ' + name + ' ' + str(value), text, flags=re.M)
    if n != 1:
        raise ValueError(f'Expected exactly one macro {name}; found {n}')
    return out

def stage(directory, species=3, fluid='mf', n=128, end_s=.004):
    directory.mkdir(parents=True, exist_ok=True)
    shutil.copy2(VENDOR/'hydro-bulk-1D.c', directory/'hydro-bulk-1D.c')
    text=(VENDOR/f'par-osc-{fluid}.h').read_text()
    for name,value in {'NSPECIES':species,'N1':n,'VERBOSE':'false',
                       'END_TIME':f'({end_s:.12g}*SEC)',
                       'OUTPUT_FILE':'"profile.dat"','LOG_FILE':'"evolution.log"',
                       'OUTPUT_INTERVAL':'(0.05*END_TIME)'}.items():
        text=patch_define(text,name,value)
    (directory/'parameters.h').write_text(text)

def command(args, cwd, logfile, timeout=120):
    started=time.perf_counter()
    p=subprocess.run(args,cwd=cwd,capture_output=True,text=True,timeout=timeout)
    (cwd/logfile).write_text(p.stdout+p.stderr)
    if p.returncode:
        raise RuntimeError(f'{args[0]} returned {p.returncode}; {cwd/logfile}')
    return time.perf_counter()-started

PROBE=r'''
#define main upstream_main
#include "hydro-bulk-1D.c"
#undef main
int main(void) {
 const double rho=2.*RHON, s=.04;
 const double u=rho2eps(rho,s)/rho-1., temp=eos2teq(rho,u);
 const double ye=rho/RHON*YE0, ym=(NSPECIES==3 ? rho/RHON*YMU0 : 0.);
 const double ae=2.*rho*KE*ye*ye, am=2.*rho*KMU*ym*ym;
 const double le=2.*MN*MN*KE/rho*get_nrate_over_aff(rho,ye,temp);
 const double lm=(NSPECIES==3 ? 2.*MN*MN*KMU/rho*get_nrate_over_aff(rho,ym,temp) : 0.);
 printf("{\"species\":%d,\"rho\":%.17g,\"u\":%.17g,\"T_MeV\":%.17g,\"Ye\":%.17g,\"Ymu\":%.17g,\"A_e\":%.17g,\"A_mu\":%.17g,\"lambda_e_s\":%.17g,\"lambda_mu_s\":%.17g,\"lambda_MC_s\":%.17g,\"A_MC\":%.17g,\"seconds_to_code\":%.17g}\n", NSPECIES,rho,u,temp/(MEV_CGS*ERG),ye,ym,ae,am,le*SEC,lm*SEC,get_1_over_tau(rho,u)*SEC,get_1_over_chi(rho),SEC);
 return 0;
}
'''

def run_probe(root, species):
    p=root/f'probe_{species}'
    stage(p,species)
    (p/'probe.c').write_text(PROBE)
    command(['gcc','-std=c99','-O2','probe.c','-lm','-o','probe'],p,'compile.log')
    command(['./probe'],p,'probe.json')
    r=json.loads((p/'probe.json').read_text())
    A=np.array([r['A_e'],r['A_mu']]);lam=np.array([r['lambda_e_s'],r['lambda_mu_s']])
    keep=A>0;A=A[keep];lam=lam[keep]
    assert np.all(lam>0)
    w=np.geomspace(lam.min()/100,lam.max()*100,1001)
    z=1j*w
    actual=np.sum(A[:,None]*z/(z+lam[:,None]),axis=0)
    one=r['A_MC']*z/(z+r['lambda_MC_s'])
    discrepancy=abs(actual-one)/A.sum()
    # Map upstream independent internal fractions into the RKTE state-space
    # response: K_f=sum(A), C=-A_i/Y_i, D=lambda_i*Y_i, L=-diag(lambda).
    Y=np.array([r['Ye'],r['Ymu']])[keep]
    C=-A/Y;D=lam*Y
    state=np.array([A.sum()+C@np.linalg.solve(zz*np.eye(len(A))+np.diag(lam),D) for zz in z])
    r.update({'bulk_viscosity_relative_match':float(abs(A.sum()/r['lambda_MC_s']-np.sum(A/lam))/np.sum(A/lam)),
              'state_space_relative_max':float(np.max(abs(state-actual))/A.sum()),
              'max_difference_over_total_strength':float(discrepancy.max()),
              'peak_angular_frequency_s':float(w[np.argmax(discrepancy)]),
              'frequency_points':len(w)})
    assert r['bulk_viscosity_relative_match']<1e-12
    assert r['state_space_relative_max']<1e-12
    if species==2:
        assert discrepancy.max()<1e-12
    np.savez_compressed(p/'response.npz',omega_s=w,exact=actual,one_stress=one,A=A,lambdas_s=lam)
    return r

def run_star(root,n,fluid):
    p=root/f'{fluid}_n{n}'
    stage(p,3,fluid,n)
    command(['gcc','-std=c99','-O2','hydro-bulk-1D.c','-lm','-o','hydro'],p,'compile.log')
    runtime=command(['./hydro'],p,'run.log')
    a=np.loadtxt(p/'evolution.log')
    # In both formats the final three columns are Mg,Mb,rho_atmosphere.
    assert np.isfinite(a).all() and a[-1,0]/SEC>=.004*(1-1e-12)
    assert not re.search(r'WARNING|ERROR', (p/'run.log').read_text(), re.I)
    z={'n':n,'fluid':fluid,'species':3,'runtime_s':runtime,'rows':len(a),
       't_end_s':float(a[-1,0]/SEC),'initial_mass_solar':float(a[0,-3]),
       'initial_baryon_mass_solar':float(a[0,-2]),
       'baryon_max_relative_drift':float(np.max(abs(a[:,-2]/a[0,-2]-1))),
       'mass_max_relative_drift':float(np.max(abs(a[:,-3]/a[0,-3]-1))),
       'central_rho_fractional_span':float(np.ptp(a[:,1])/a[0,1])}
    return z

def main():
    p=argparse.ArgumentParser();p.add_argument('--evolve',action='store_true');p.add_argument('--output',type=Path,default=ROOT/'results/hydro_bridge');a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    result={'source_url':'https://github.com/giovannicamelio/hydro-bulk-1D',
            'source_commit':COMMIT,'source_hashes':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in VENDOR.iterdir() if f.is_file()},
            'compiler':subprocess.check_output(['gcc','--version'],text=True).splitlines()[0],
            'parameters':'published oscillation model; species3 modified muons, s=.04, rho_c=2 rho_n; n128/256, t=.004s overrides',
            'scope':'Independent published model-EOS comparator, not the Internal11 SFHo star or a neutrino transport solution.',
            'constitutive':[run_probe(a.output,s) for s in (2,3)],'stellar_runs':[]}
    if a.evolve:
        for n in (128,256):
            for fluid in ('mf','mc'):
                result['stellar_runs'].append(run_star(a.output,n,fluid))
        common=np.linspace(0.,.004,2001)
        curves={}
        for fluid in ('mf','mc'):
            for n in (128,256):
                raw=np.loadtxt(a.output/f'{fluid}_n{n}/evolution.log')
                t=raw[:,0]/SEC
                if not (np.isfinite(raw).all() and np.all(np.diff(t)>0)
                        and t[0]<=0 and t[-1]>=.004):
                    raise ValueError(f'Invalid time coverage: {fluid} N={n}')
                curves[fluid,n]=np.interp(common,t,raw[:,1]/raw[0,1])
        pairs={'model_diff_n128':(('mf',128),('mc',128)),
               'model_diff_n256':(('mf',256),('mc',256)),
               'grid_diff_mf':(('mf',128),('mf',256)),
               'grid_diff_mc':(('mc',128),('mc',256))}
        comparison={key:float(np.max(abs(curves[left]-curves[right])))
                    for key,(left,right) in pairs.items()}
        (a.output/'grid_comparison.json').write_text(json.dumps(comparison,indent=2)+'\n')
        result['comparison_definition']='max absolute difference of individually initial-normalized central densities, linear interpolation on 2001 common times from 0 to 4 ms; not a continuum error bound'
    (a.output/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__': main()
