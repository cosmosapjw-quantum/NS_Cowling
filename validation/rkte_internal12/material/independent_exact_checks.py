"""Independent exact-rational checks of the fixed E certificate.

No project solver/verifier imports. Frequency responses are recomputed in
relaxation-time/modulus coordinates; tails and curvature use rational bounds.
This supplements, rather than replaces, replay of the interval partition.
"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal, localcontext
import json, hashlib, math, platform, time

import argparse

if not __debug__:
    raise RuntimeError('Exact certificate checks require Python without -O.')
ROOT=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--output', type=Path, default=Path('E_independent_exact_checks.json'))
args=parser.parse_args()
INPUTS=[ROOT/'certificate.json',ROOT/'interval_partition.json',
        ROOT/'data/gfz_fs1.json',
        ROOT/'certify_continuum.py',ROOT/'verify_certificate.py']

def hashes():
    return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in INPUTS}
def exact(x):return F(str(x))
def text(x):
    with localcontext() as c:
        c.prec=50
        return str(Decimal(x.numerator)/Decimal(x.denominator))

before=hashes();start=time.perf_counter()
C=json.loads(INPUTS[0].read_text(),parse_float=Decimal)
D=json.loads(INPUTS[2].read_text(),parse_float=Decimal)
assert C['data_sha256']==before[str(INPUTS[2])]
H=exact(D['eta'][1]);eta_lo=exact(D['eta'][0]);t=exact(C['time_s'])
rows=[[exact(x) for x in r] for r in D['data']];n=len(rows)
y=list(map(exact,C['dual_decimal']));assert len(y)==4*n+2
assert all(v>=0 for v in y)
delta=exact(C['delta_dimensionless']);assert delta>=0
a=[y[i]-y[2*n+i] for i in range(2*n)]
c0=y[-2]-y[-1]

# Witness is regular: convert normalized viscosity masses z into physical
# Maxwell moduli g=H*z*lambda and relaxation times tau=1/lambda.
atoms=[]
for ls,zs in C['witness_support_lambda_normalized_viscosity']:
    lam,z=exact(ls),exact(zs);assert lam>0 and z>0
    atoms.append((1/lam,H*z*lam))
eta_s=H*exact(C['witness_solvent_normalized']);assert eta_s>=0
eta=eta_s+sum((g*tau for tau,g in atoms),F(0))
eta_margins=[eta-eta_lo,H-eta];assert min(eta_margins)>0
observations=[];margins=[]
for w,gp,gpp in rows:
    storage=F(0);loss=eta_s*w
    for tau,g in atoms:
        q=w*tau
        storage+=g*q*q/(1+q*q)
        loss+=g*q/(1+q*q)
    observations.append([text(storage),text(loss)])
    margins += [storage/gp-F(98,100),F(102,100)-storage/gp,
                loss/gpp-F(98,100),F(102,100)-loss/gpp]
assert min(margins)>0

# All fast modes are positive. For the slowest atom, the odd Maclaurin
# polynomial of exp(-z) is a rigorous lower bound by the Taylor remainder.
tau,g=max(atoms,key=lambda p:p[0]);z=t/tau
exp_lower=sum(((-z)**k/F(math.factorial(k)) for k in range(40)),F(0))
assert exp_lower>0
lower=g*exp_lower
public_lower=F('1.82455573');assert lower>public_lower

# Upper objective: exact decimal dual and interval right hand sides.
b=[F('1.02')]*(2*n)+[F('-.98')]*(2*n)+[F(1),-eta_lo/H]
upper=H/t*(sum((v*q for v,q in zip(y,b)),F(0))+delta)
public_upper=exact(C['published_upper_ceiling_Pa']);assert upper<public_upper

# e > sum_{k=0}^20 1/k!, sqrt(3)>1732050807/10^9, all exact.
# These imply rational upper estimates for the analytic curvature bound.
e_lower=sum((F(1,math.factorial(k)) for k in range(21)),F(0))
sqrt3_lower=F(1732050807,10**9);assert sqrt3_lower**2<3
curvature=1/e_lower+12/e_lower**2+27/e_lower**3
for j,(w,gp,gpp) in enumerate(rows):
    curvature+=abs(a[j])*H*w/(2*gp)
    curvature+=abs(a[n+j])*H*w/gpp*F(2,3)/sqrt3_lower
assert curvature<F(4)

# Analytic tails use conservative rational exponential bounds, not mpmath.
# On x<=-30: lambda <= e_lower^(-30).
# On x>=25: lambda >= e_lower^25 and z exp(-z)<=6/z^2,
# following exp(z)>=z^3/6 for every positive z.
ell=e_lower**(-30);upper_lam_lower=e_lower**25
left=c0+delta-t*ell
right=c0+delta-F(6)/(t*upper_lam_lower)**2
for j,(w,gp,gpp) in enumerate(rows):
    left-=abs(a[j])*H/gp*ell+abs(a[n+j])*H/(gpp*w)*ell**2
    right+=a[n+j]*H*w/gpp
    right-=abs(a[j])*H*w*w/(gp*upper_lam_lower)
    right-=abs(a[n+j])*H*w**3/(gpp*upper_lam_lower**2)
assert left>0 and right>0

after=hashes();assert after==before
record={
 'status':'all exact-rational inequalities passed',
 'assertion_tested':'fixed witness feasibility in tau/modulus coordinates; conservative supremum lower; exact dual upper objective; independent global curvature and two tails',
 'not_replaced':'interval-partition endpoint replay remains the mpmath fixed verifier obligation',
 'input_hashes_before':before,'input_hashes_after':after,
 'python':platform.python_version(),'arithmetic':'fractions.Fraction exact rational; Decimal used only to print',
 'atom_count':len(atoms),'solvent_viscosity_Pas':text(eta_s),
 'witness_viscosity_Pas':text(eta),'minimum_normalized_frequency_margin':text(min(margins)),
 'witness_lower_Pa_from_one_atom_Taylor39':text(lower),
 'published_supremum_lower_Pa':text(public_lower),
 'exact_dual_objective_upper_Pa':text(upper),'published_supremum_upper_Pa':text(public_upper),
 'independent_curvature_bound':text(curvature),'curvature_budget':'4',
 'independent_lower_tail_margin':text(left),'independent_upper_tail_margin':text(right),
 'observables_storage_loss_Pa':observations,'runtime_s':time.perf_counter()-start}
args.output.write_text(json.dumps(record,indent=2))
print(json.dumps({k:v for k,v in record.items() if not k.startswith('input_') and not k.startswith('observables_')},indent=2))
