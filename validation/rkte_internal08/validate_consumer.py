import json,numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp
from thermal_trajectory import EOS,Source
from compose_eos.rkte_thermochemical import thermal_rhs,event_tangent
a=np.load('sfho_rates_grid.npy');rows=np.array(json.load(open('sfho_isochore_rows.json')))
prev=json.load(open('sfho_trajectories.json'));out=[]
for p in prev['rows']:
    n=p['n'];eos=EOS(rows,n);s=Source(eos,a)
    for r in p['runs']:
        ar=np.load(f"trajectory_{n}_{r['key']}.npz")['full'];mx=0.;mr=0.
        for T,Y in ar[:,1:3]:
            e,c,aff,ey,entropy,_=eos.state(T,Y);g,Q,*_=s.vals(T,Y);f=thermal_rhs(T,n,c,ey,aff,g,Q);v=s.rhs(0,[T,Y,0,0])
            mx=max(mx,float(np.max(abs(f-v))));mr=max(mr,abs(c*f[0]+ey*f[1]+f[2])/max(abs(f[2]),1e-300))
        P=np.array(r['tangent']['P']);x0=np.array([p['T0']/5,r['Y0']/.01]);xf=np.array([ar[-1,1]/5,ar[-1,2]/.01]);fi=s.rhs_scaled(0,x0);ff=s.rhs_scaled(r['time_s'],xf)
        Z=event_tangent(P,ff,[1,0]);flowerr=float(np.linalg.norm(P@fi-ff)/np.linalg.norm(ff))
        def hit(x):
            def evt(t,z):return z[0]-1.6/5
            evt.terminal=True;evt.direction=-1
            sol=solve_ivp(s.rhs_scaled,(0,3.),x,events=evt,method='Radau',rtol=2e-11,atol=2e-13,first_step=1e-8)
            if not sol.success or len(sol.t_events[0])!=1:raise RuntimeError(sol.message)
            return sol.y[1,-1]
        h=1e-3;v=np.array([0,h]);fd=(hit(x0+v)-hit(x0-v))/(2*h)
        out.append(dict(n=n,key=r['key'],consumer_max_abs=mx,pointwise_energy_relative=mr,flow_identity_relative=flowerr,event_dYf_dYi=float(Z[1,1]),event_fd=float(fd),event_fd_abs_error=float(abs(fd-Z[1,1]))))
        print(json.dumps(out[-1]),flush=True)
Path('event_consumer.json').write_text(json.dumps(out,indent=2))
