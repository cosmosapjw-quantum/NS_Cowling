"""Fixed G17 actual end-to-end fixtures, no new physical family claim."""
import json,copy
from pathlib import Path
from compose_modes.contracts import quantity,REQUEST_SCHEMA,validate_config
Q=quantity
def c(cid,sector,domain,budget,*,rho=3.,op="spectrum",backend="fortran_native",**kw):
    return dict(case_id=cid,operation=op,background=dict(kind="kr_polytrope",K_km2=100.,index=1.,rho_c_1e15=rho),
      perturbation=dict(sector=sector,ell=0 if sector=="radial" else 2,m=0 if sector=="radial" else -1,
         closure="equilibrated",boundary="free_surface" if sector=="radial" else "retarded_outgoing"),
      spectral_domain=domain,accuracy=dict(backend=backend,precision_digits=16,operator_budget=budget,
          frequency_budget=64,timeout_seconds=120,rtol=2e-8,mesh=24 if sector!="radial" else 128,**kw))
def disk(k,r,seeds):return dict(kind="complex_disk",center=Q(k.real,k.imag,"Momega"),radius=r,sheet="retarded_right_upper_ray",seeds=[Q(x.real,x.imag,"Momega") for x in seeds])
def radial(n=0):return dict(kind="radial_interval",lower=-1e9,upper=1e10,unit="rad2/s2",n_max=n)
cases=[c("radial_stable","radial",radial(),9000),
       c("radial_unstable","radial",radial(),9000,rho=5.7),
       c("radial_neutral","radial",radial(),9000,rho=5.662802687529674),
       c("axial_pole","axial",disk(.4115693162885251-.2112025752864397j,.006,[.4115693162885251-.2112025752864397j]),34000,angle=1.5),
       c("axial_empty","axial",disk(.44-.2112j,.003,[]),47000,angle=1.5),
       c("axial_incomplete","axial",disk(.4115693162885251-.2112025752864397j,.006,[]),6500,angle=1.5),
       c("polar_pole","polar",disk(.11247297592073358-5.758341740254723e-5j,.003,[.11247297592073358-5.758341740254723e-5j]),71000,angle=1.5),
       c("axial_response","axial",dict(kind="response_points",frequencies=[Q(.15,0.,"Momega"),Q(.2,.03,"Momega")],sheet="retarded_right_upper_ray",source=dict(kind="axial_master_derivative_jump",jump=Q(1.,0.,"1"))),8500,op="response",angle=1.5),
       c("zero","polar",dict(kind="zero_sector"),3000),
       c("unsupported","polar",disk(.2-.1j,.005,[]),1000),
       c("rejected","radial",radial(),1000,rho=20.),
       c("timeout","radial",radial(),1000,backend="python_reference")]
cases[5]["accuracy"]["frequency_budget"]=4
cases[8]["perturbation"]["boundary"]="stationary_constraint"
cases[9]["perturbation"]["rotation"]=.1
cases[-1]["accuracy"]["timeout_seconds"]=.001
config=dict(schema=REQUEST_SCHEMA,cases=cases);validate_config(config)
Path("examples/full_gr/mixed_request.json").write_text(json.dumps(config,indent=2)+"\n")
one=dict(schema=REQUEST_SCHEMA,cases=[dict(cases[0],case_id="direct")])
Path("examples/full_gr/radial_request.json").write_text(json.dumps(one,indent=2)+"\n")
print("cases",len(cases),"declared budget",sum(x["accuracy"]["operator_budget"] for x in cases))
