import json,hashlib,sys
from pathlib import Path
import numpy as np
from compose_modes.background_adapters import SCHEMA,FIELDS,UNIT,GAUGE,sha
R=Path.cwd();A=R/"artifacts/full_gr/G22";S=Path(sys.argv[1])
mat=json.loads((R/"specs/full_gr/axisymmetric_equilibrium_matrix.json").read_text())
receipts=json.loads((A/"run_receipts.json").read_text())["rows"]
P=S/"packets";P.mkdir(exist_ok=True)
index=[]
for row in receipts:
    id=row["id"];p=S/"runs"/(id+".txt");assert sha(p)==row["raw_sha256"] and row["status"]=="COMPLETED_RAW"
    isid=row["provider"]=="RNSID";prefix="G22ID" if isid else "G22"
    lines=p.read_text().splitlines();meta=[l.split()[1:] for l in lines if l.startswith(prefix+"_META ")];g=[l.split()[1:] for l in lines if l.startswith(prefix+"_GLOBAL ")]
    assert len(meta)==len(g)==1 and lines.count(prefix+"_END")==1
    meta=meta[0];g=list(map(float,g[0]));ns,nm,ell=map(int,meta[:3])
    assert (ns,nm,ell)==(row["ns"],row["nm"],row["lmax"]) and abs(float(meta[3])-row["smax"])<1e-14
    arr=np.array([list(map(float,l.split()[1:])) for l in lines if l.startswith(prefix+"_GRID ")]).reshape(ns,nm,-1)
    s=arr[:,0,0];mu=arr[0,:,1];assert np.all(arr[:,:,0]==s[:,None]) and np.all(arr[:,:,1]==mu[None,:])
    if isid:
        assert len(g)==12 and arr.shape[-1]==11 and (meta[5]=="diff")== (row["law"]=="keh_j")
        ec,hc,ratio,re,Re,M,Mb,J,O,Ok,Oe,tw=g;rawQ=grv2=grv3=None
        local=arr[:,:,10];Oc=float(local[0,0])
        if row["law"]=="uniform":assert np.max(abs(local-O))<1e-13
    else:
        assert len(g)==14 and arr.shape[-1]==10
        ec,hc,ratio,re,Re,M,Mb,J,O,Ok,rawQ,tw,grv2,grv3=g
        ec/=100;re*=10;Re*=10;M*=10;Mb*=10;J*=100;O/=10;Ok/=10;rawQ*=1000;Oe=Oc=O
        arr[:,:,5]/=10;arr[:,:,6:8]/=100
        local=np.full((ns,nm),O)
    assert abs(ec-mat["model"]["e_c_mass_units"])<1e-14 and abs(hc-mat["model"]["h_c"])<1e-14 and abs(ratio-row["axis_ratio"])<1e-14
    arrays=dict(s=s,mu=mu,**dict(zip(FIELDS, [arr[:,:,i] for i in range(2,10)]+[local])))
    f=P/(id+".npz");np.savez_compressed(f,**arrays)
    m=dict(schema=SCHEMA,model_id=id,provider=row["provider"],units=UNIT,gauge=GAUGE,
      radius_definition="isotropic_equatorial_coordinate_radius",shape=[ns,nm],length_unit_km=mat["model"]["length_unit_km"],K=100.,rho0_c=mat["model"]["rho0_c_mass_units"],central_h=hc,law=row["law"],Ahat=row["Ahat"],packet=f.name,packet_sha256=sha(f),
      source_commit=mat["external"]["rnsid_commit" if isid else "rns_commit"],source_raw_sha256=row["raw_sha256"],binary_sha256=row["binary_sha256"],matrix_sha256=sha(R/"specs/full_gr/axisymmetric_equilibrium_matrix.json"),source_job={k:v for k,v in row.items() if k!="argv"},
      globals=dict(M=M,Mb=Mb,J=J,Re=Re,re=re,Omega=O,Omega_c=Oc,Omega_e=Oe,OmegaK=Ok,TW=tw,Qraw=rawQ,grv2=grv2,grv3=grv3,axis_ratio=ratio))
    mf=P/(id+".json");mf.write_text(json.dumps(m,indent=2,allow_nan=False)+"\n");index.append(dict(model_id=id,manifest=mf.name,manifest_sha256=sha(mf),packet=f.name,packet_sha256=sha(f),bytes=f.stat().st_size))
(A/"packet_index.json").write_text(json.dumps(index,indent=2)+"\n")
print("PACKETS",len(index),sum(x["bytes"] for x in index))
