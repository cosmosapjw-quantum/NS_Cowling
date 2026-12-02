"""Energy-preserving midpoint time evolution of the pressure-led Ritz equations.

This check uses the same spatial discretization but an independent time stepping
and spectral peak extractor. Frequencies are not supplied to the peak selector.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, solve
from scipy.signal import find_peaks
from scipy.optimize import minimize_scalar
from pressure import block, geometry, EquilibriumAdapter, C_LIGHT, ROOT, sha


def evolution(bg,d,q,dt,end):
    pt=geometry(bg,q)
    b=block(pt,d)
    K,G=b["stiff"],b["gyro"]
    vals,V=eigh(K)
    if min(vals)<-1e-10*max(vals):
        raise ValueError("compression Gram form lost positivity")
    Q=(V*np.sqrt(np.maximum(vals,0)))@V.T
    n=K.shape[0]; O=np.zeros_like(K)
    # d/dtau(Q*x,v) = [[0,Q],[-Q,-iG]] @ (Q*x,v)
    A=np.block([[O,Q],[-Q,-1j*G]])
    identity=np.eye(2*n)
    M=solve(identity-dt/2*A, identity+dt/2*A)
    x=b["s"]*b["Vh"][:,0]; x=x/np.linalg.norm(x)
    w=np.concatenate((Q@x,np.zeros(n))).astype(complex)
    count=int(round(end/dt))
    signal=np.empty(count,complex); E0=np.vdot(w,w).real; err=0.
    for j in range(count):
        signal[j]=x@w[n:]
        if j%(max(1,count//100))==0:
            err=max(err,abs(np.vdot(w,w).real/E0-1))
        w=M@w
    t=np.arange(count)*dt
    window=np.hanning(count)
    f=np.fft.fftfreq(count,dt)*2*np.pi
    spectrum=np.abs(np.fft.ifft(window*signal))**2
    idx=np.fft.fftshift(np.arange(count))
    peaks=find_peaks(spectrum[idx])[0]
    peaks=idx[peaks]
    # Match the finite previously specified local frequency interval of pressure.py.
    peaks=peaks[(abs(f[peaks])>.025)&(abs(f[peaks])<2.0)]
    out=[]
    for sign in (-1,1):
        p=peaks[f[peaks]*sign>0]
        p=p[np.argsort(-spectrum[p])]
        for i in p[:4]:
            step=2*np.pi/(dt*count)
            ans=minimize_scalar(lambda z:-abs(np.sum(window*signal*np.exp(1j*z*t)))**2,
                bounds=(f[i]-step,f[i]+step),method="bounded",options={"xatol":1e-12})
            z=ans.x
            # midpoint's exact phase relation for a pure linear mode.
            lam=2*np.tan(z*dt/2)/dt
            unit=C_LIGHT/(2*np.pi*bg.L*bg.re)
            out.append(dict(signed_sigma_hz=float(z*unit),midpoint_corrected_sigma_hz=float(lam*unit),
                 relative_power=float(spectrum[i]/max(spectrum))))
    return dict(degree=d,q=q,dt=dt,end_tau=end,steps=count,relative_energy_drift=err,
        antihermitian_max=float(np.max(abs(A.conj().T+A))),
        physical_duration_ms=end*bg.re*bg.L/C_LIGHT*1e3,
        Fourier_spacing_hz=C_LIGHT/(end*bg.re*bg.L),peaks=out)


def main(packets,output):
    index = {r["model_id"]:r for r in json.loads((ROOT/"artifacts/full_gr/G22/packet_index.json").read_text())}
    rows=[]
    for name in ("id_BU0_401","id_BU4_401","id_BU8_401"):
        p=packets/(name+".json")
        assert sha(p)==index[name]["manifest_sha256"]
        bg=EquilibriumAdapter.load(p,interpolation="parity_even")
        for d,dt,end in ((6,.08,1600),(6,.04,1600),(6,.08,2200)):
            r=evolution(bg,d,44,dt,end)
            rows.append(dict(model=name,**r))
            print(name,dt,end,r["relative_energy_drift"],
                  [(round(v["midpoint_corrected_sigma_hz"],3),round(v["relative_power"],5)) for v in r["peaks"]],flush=True)
    output.write_text(json.dumps(dict(scope="same spatial weak QEP, independent midpoint IVP peak measurement",rows=rows),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path); p.add_argument("output",type=Path)
    a=p.parse_args(); main(a.packets,a.output)
