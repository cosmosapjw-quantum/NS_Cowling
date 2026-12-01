"""Verify a fixed certificate without NumPy, SciPy, optimisation or grid LP.

The inputs define exact decimal coefficients. mpmath interval arithmetic with
outward rounding encloses every evaluation. The partition and the analytic
tail estimates cover every positive rate; finite sampling is not substituted.
"""
from pathlib import Path
import json,hashlib,time,argparse
from mpmath import mp,iv

def verify(data_path,certificate_path,partition_path,output_path=None,precision=50):
    if not __debug__:
        raise RuntimeError('Certificate verification requires assertions; run Python without -O.')
    start=time.perf_counter();iv.dps=precision;mp.dps=precision+40
    D=json.loads(Path(data_path).read_text());C=json.loads(Path(certificate_path).read_text());parts=json.loads(Path(partition_path).read_text())
    assert C['data_sha256']==hashlib.sha256(Path(data_path).read_bytes()).hexdigest()
    rows=D['data'];n=len(rows);nf=2*n;assert n>0
    w=[iv.mpf(str(a[0])) for a in rows];gp=[iv.mpf(str(a[1])) for a in rows];gpp=[iv.mpf(str(a[2])) for a in rows]
    eta_lo,eta_hi=[iv.mpf(str(a)) for a in D['eta']]
    y=[iv.mpf(str(a)) for a in C['dual_decimal']];assert len(y)==4*n+2
    low=lambda v:mp.mpf(v._mpi_[0]);high=lambda v:mp.mpf(v._mpi_[1])
    assert low(eta_hi)>0 and low(eta_lo)>=0 and high(eta_lo)<=low(eta_hi)
    assert all(low(v)>0 for v in w+gp+gpp)
    assert all(low(v)>=0 for v in y)
    coeff=[y[i]-y[nf+i] for i in range(nf)];const=y[-2]-y[-1]
    t=iv.mpf(str(C['time_s']));delta=iv.mpf(C['delta_dimensionless']);M=iv.mpf(C['curvature_used'])
    assert low(t)>0 and low(delta)>=0 and low(M)>0
    active=[i for i in range(nf) if high(abs(coeff[i]))>0]
    def kernels(lam):
        return [eta_hi/gp[j]*lam*w[j]**2/(lam**2+w[j]**2) for j in range(n)]+[eta_hi/gpp[j]*w[j]*lam**2/(lam**2+w[j]**2) for j in range(n)]
    def residual(x):
        lam=iv.exp(iv.mpf(x));s=const-t*lam*iv.exp(-t*lam)
        for i in active:
            j=i%n
            f=eta_hi/gp[j]*lam*w[j]**2/(lam**2+w[j]**2) if i<n else eta_hi/gpp[j]*w[j]*lam**2/(lam**2+w[j]**2)
            s+=coeff[i]*f
        return s
    curvature=iv.exp(-1)+12*iv.exp(-2)+27*iv.exp(-3)
    for j in range(n):
        curvature+=abs(coeff[j])*eta_hi*w[j]/(2*gp[j])+abs(coeff[n+j])*eta_hi*w[j]/gpp[j]*2/(3*iv.sqrt(3))
    assert high(curvature)<low(M)
    # Read, sort and check the full partition; stored margins are not trusted.
    parts=sorted(parts,key=lambda z:mp.mpf(z[0]));xl,xr=C['x_domain']
    assert mp.mpf(parts[0][0])==xl and mp.mpf(parts[-1][1])==xr
    cache={};minmargin=mp.inf
    def at(x):
        if x not in cache:cache[x]=residual(x)
        return cache[x]
    for i,(a,b,_) in enumerate(parts):
        aa,bb=mp.mpf(a),mp.mpf(b);assert aa<bb
        if i: assert mp.mpf(parts[i-1][1])==aa
        endpoint=min(low(at(a)),low(at(b)))
        margin=iv.mpf(endpoint)+delta-M*(iv.mpf(b)-iv.mpf(a))**2/8
        assert low(margin)>=0
        minmargin=min(minmargin,low(margin))
    ell=iv.exp(xl);uu=iv.exp(xr)
    assert low(t*uu)>1
    lower_tail=const+delta-t*ell
    upper_tail=const+delta-t*uu*iv.exp(-t*uu)
    for j in range(n):
        lower_tail-=abs(coeff[j])*eta_hi/gp[j]*ell+abs(coeff[n+j])*eta_hi/(gpp[j]*w[j])*ell**2
        upper_tail+=coeff[n+j]*eta_hi*w[j]/gpp[j]
        upper_tail-=abs(coeff[j])*eta_hi*w[j]**2/(gp[j]*uu)+abs(coeff[n+j])*eta_hi*w[j]**3/(gpp[j]*uu**2)
    assert low(lower_tail)>0 and low(upper_tail)>0
    # No zero-rate atom is used in this regular witness.
    support=C['witness_support_lambda_normalized_viscosity'];solvent=iv.mpf(C['witness_solvent_normalized'])
    assert low(solvent)>=0
    total=solvent;observables=[iv.mpf(0)]*n+[solvent*eta_hi*w[j]/gpp[j] for j in range(n)];objective=iv.mpf(0)
    for l,v in support:
        lam,z=iv.mpf(l),iv.mpf(v);assert low(lam)>0 and low(z)>0
        fs=kernels(lam);observables=[a+z*b for a,b in zip(observables,fs)]
        total+=z;objective+=eta_hi*z*lam*iv.exp(-t*lam)
    margins=[a-iv.mpf('.98') for a in observables]+[iv.mpf('1.02')-a for a in observables]+[1-total,total-eta_lo/eta_hi]
    assert all(low(a)>0 for a in margins)
    b=[iv.mpf('1.02')]*nf+[iv.mpf('-.98')]*nf+[iv.mpf(1),-eta_lo/eta_hi]
    upper=(sum((yi*bi for yi,bi in zip(y,b)),iv.mpf(0))+delta)*eta_hi/t
    public=iv.mpf(C['published_upper_ceiling_Pa']);assert high(upper)<low(public)
    record={'status':'verified','method':'fixed certificate replay; no optimiser imported or executed',
       'precision_decimal':precision,'data_sha256':C['data_sha256'],'interval_count':len(parts),
       'minimum_verified_partition_margin':mp.nstr(minmargin,30),'minimum_witness_margin':mp.nstr(min(low(a) for a in margins),30),
       'reported_public_upper_Pa':C['published_upper_ceiling_Pa'],
       'objective_lower_numeric':mp.nstr(low(objective),40),'objective_upper_numeric':mp.nstr(high(upper),40),
       'runtime_s':time.perf_counter()-start}
    if output_path:Path(output_path).write_text(json.dumps(record,indent=2))
    return record

