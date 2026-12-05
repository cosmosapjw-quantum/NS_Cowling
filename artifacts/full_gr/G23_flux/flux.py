"""G23 coupled metric-fluid transmission with independently measured Lorenz flux."""
import argparse
from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"G23_transmission/patch"))
from transmit import (DERIV, FREQ, Layer, M, N, NormalizedPoint, Point, STEP,
                      axis_rule, evaluations, jet_blocks, old, physical, relative, surface, trial)
from trace_rank import (NORMAL, SPACETIME, TAN, adm_delta, direct_delta, flatten,
                        geometry, symmetric)

NORMAL_SLOTS = [k for k, (a,b) in enumerate(zip(*SPACETIME)) if NORMAL in (a,b)]
THETA_RANGE = (.62, 1.13)


def lorenz(g, dg, h, dh):
    inverse = np.linalg.inv(g)
    lower = (dg.transpose(0,2,1)+dg.transpose(2,0,1)-dg.transpose(1,2,0))/2
    connection = np.einsum("ij,abj->iab", inverse, lower)
    cov = dh-np.einsum("iab,ic->abc",connection,h)-np.einsum("iac,bi->abc",connection,h)
    return np.einsum("ab,abc->c",inverse,cov)-.5*np.einsum("ab,cab->c",inverse,cov)


def expand_trace(z, w, m):
    h = symmetric(z[0])
    dh = np.array([-1j*w*h, symmetric(z[1]), symmetric(z[2]), 1j*m*h])
    return h, dh


def tube_rows(g, dg, z, w, m):
    h, dh = expand_trace(z,w,m)
    qk = adm_delta(geometry(g,dg),h,dh)
    return np.r_[qk[:6],h[SPACETIME][NORMAL_SLOTS],qk[6:],lorenz(g,dg,h,dh)]


def unpull(h, dh, shape):
    inverse = np.eye(4)
    inverse[1,2] = -shape[1]
    derivative = np.zeros((4,4))
    derivative[1,2] = -shape[2]
    theta = derivative.T@h@inverse+inverse.T@dh[2]@inverse+inverse.T@h@derivative
    return (inverse.T@h@inverse)[SPACETIME], (inverse.T@dh[1]@inverse)[SPACETIME], theta[SPACETIME]



# The solver below is adapted from G23_darmois/transmit.py. The locked
# predecessor is unchanged; the same reduced bulk and junction rows are used.
sys.path.insert(0,str(HERE.parent/"G23_next/tensor"))
from tensor_action import geometry as tensor_geometry, covariant_second
from patch import fields, expand

def norm(a): return float(np.linalg.norm(a))

def maxnorm(a): return float(np.max(np.linalg.norm(np.asarray(a),axis=-1)))

def flux_jet(point, data, shape, w, m):
    """Independent trace-reversed tensor jet, in original coordinates."""
    dx,dxx=shape[1:]
    h,dh,ddh=expand(fields(physical(data,dx,dxx))[0],w,m)
    g,dg,ddg=point.g,point.dg,point.ddg
    inv,dinv,G,dG=point.inv,point.dinv,point.G,point.dG
    ddinv=np.array([[inv@dg[a]@inv@dg[b]@inv+inv@dg[b]@inv@dg[a]@inv-inv@ddg[a,b]@inv
                     for b in range(4)] for a in range(4)])
    tr=np.sum(inv*h)
    dt=np.einsum("aij,ij->a",dinv,h)+np.einsum("ij,aij->a",inv,dh)
    ddt=(np.einsum("abij,ij->ab",ddinv,h)+np.einsum("aij,bij->ab",dinv,dh)
         +np.einsum("bij,aij->ab",dinv,dh)+np.einsum("ij,abij->ab",inv,ddh))
    psi=h-.5*g*tr
    dp=dh-.5*(dg*tr+np.einsum("a,ij->aij",dt,g))
    ddp=ddh-.5*(ddg*tr+np.einsum("a,bij->abij",dt,dg)
                 +np.einsum("b,aij->abij",dt,dg)+np.einsum("ab,ij->abij",ddt,g))
    _,gamma,dgamma,*_=tensor_geometry((g,dg,ddg))
    c1,c2=covariant_second((psi,dp,ddp),gamma,dgamma)
    z=np.einsum("pa,pab->b",inv,c1)
    cz=np.einsum("pa,qpab->qb",inv,c2)
    k=np.array([0.,1.,-dx,0.])
    s=k@inv@k
    assert abs(s.imag)<1e-12 and s.real>0
    nu=inv@k/np.sqrt(s.real)
    Q=(cz+cz.T-g*np.sum(inv*cz))/2
    return dict(h=h,z=z,cz=cz,J=nu@cz,Q=Q,nu=nu,k=k,s=s.real)

def flux_residual(point,data,shape,w,m):
    j=flux_jet(point,data,shape,w,m)
    raw,red,z=point.apply(physical(data,shape[1],shape[2]),w,m)
    E,D=symmetric(raw[:M]),symmetric(red[:M])
    F=old.einstein(point.g,point.dg,point.ddg)-8*np.pi*point.bg.stress(point.x)
    nu=j["nu"]; h=j["h"]; inv=point.inv
    delta_n=-inv@h@nu+.5*nu*(nu@h@nu)
    j.update(E=nu@E,D=nu@D,normal_variation=delta_n@F,
             tensor_split=norm(E-D-j["Q"]),z_agreement=norm(z-j["z"]),
             background_norm=norm(F),density=float(np.real(point.n)))
    return j

def pad(v):
    z=np.zeros((6,N),complex)
    z[:,:v.shape[1]]=v
    return z

def wide_rule(k,n,h,d):
    if d==0: return axis_rule(k,n,h,d)
    lo=min(max(k-2,0),n-5)
    nodes=np.arange(lo,lo+5); x=nodes-k
    A=np.array([x**r for r in range(5)],float)
    rhs=np.zeros(5);rhs[d]=(1 if d==1 else 2)/h**d
    return list(zip(nodes,np.linalg.solve(A,rhs)))

def jet_from_grid(a,i,j,ys,th,wide=False):
    weights=wide_rule if wide else axis_rule
    return pad(np.array([sum(c*b*a[p,q] for p,c in weights(i,len(ys),ys[1]-ys[0],d)
                for q,b in weights(j,len(th),th[1]-th[0],e)) for d,e in DERIV]))

def flux_diagnostic(I,O,ys,th,data,point_at,worldtube,w,m):
    rows=[]
    for j in range(2,len(th)-2):
        t=th[j]; shape=worldtube(t)[0]
        pts=[point_at(s,len(ys[0])-1 if s==0 else 0,j) for s in (0,1)]
        analytic=[flux_residual(p,data(s,0.,t),shape,w,m) for s,p in enumerate(pts)]
        cases=[]
        for wide in (False,True):
            numerical=[flux_residual(p,jet_from_grid(a,len(ys[0])-1 if s==0 else 0,j,ys[s],th,wide),shape,w,m)
                       for s,(a,p) in enumerate(zip((I,O),pts))]
            cases.append(numerical)
        def summary(pair):
            a,b=pair
            diff=lambda key: b[key]-a[key]
            jv=diff("J")
            return dict(J=jv,z=diff("z"),normal_E=diff("E"),normal_D=diff("D"),
                        normal_variation=diff("normal_variation"),
                        identity=2*(diff("E")-diff("D"))-jv,
                        tangential_defect=2*b["nu"]@(b["Q"]-a["Q"])-jv,
                        split=max(a["tensor_split"],b["tensor_split"]),
                        z_agreement=max(a["z_agreement"],b["z_agreement"]),
                        background_norm=max(a["background_norm"],b["background_norm"]),
                        inner_density=a["density"])
        aa=summary(analytic); ss,hh=map(summary,cases)
        rows.append((t,aa,ss,hh))
    mid=rows[len(rows)//2]
    def norms(which,key): return maxnorm([r[which][key] for r in rows])
    def vector(v): return [v.real.tolist(),v.imag.tolist()]
    return dict(theta_mid=float(mid[0]),sample_count=len(rows),
        analytic_J_max=norms(1,"J"),numeric_J_max=norms(2,"J"),wide_J_max=norms(3,"J"),
        numeric_J_error_max=maxnorm([r[2]["J"]-r[1]["J"] for r in rows]),
        wide_J_error_max=maxnorm([r[3]["J"]-r[1]["J"] for r in rows]),
        midpoint_analytic_J=vector(mid[1]["J"]),midpoint_numeric_J=vector(mid[2]["J"]),
        midpoint_wide_J=vector(mid[3]["J"]),
        midpoint_J_error=norm(mid[2]["J"]-mid[1]["J"]),
        midpoint_wide_error=norm(mid[3]["J"]-mid[1]["J"]),
        analytic_Z_jump=norms(1,"z"),numeric_Z_jump=norms(2,"z"),wide_Z_jump=norms(3,"z"),
        analytic_normal_E=norms(1,"normal_E"),numeric_normal_E=norms(2,"normal_E"),
        analytic_normal_D=norms(1,"normal_D"),numeric_normal_D=norms(2,"normal_D"),
        analytic_normal_variation=norms(1,"normal_variation"),numeric_normal_variation=norms(2,"normal_variation"),
        analytic_flux_identity=norms(1,"identity"),numeric_flux_identity=norms(2,"identity"),
        wide_flux_identity=norms(3,"identity"),analytic_tangent_defect=norms(1,"tangential_defect"),
        numeric_tangent_defect=norms(2,"tangential_defect"),
        source_prediction_error=maxnorm([r[2]["J"]+2*r[1]["normal_D"]-2*r[1]["normal_E"] for r in rows]),
        analytic_tensor_split=max(r[1]["split"] for r in rows),
        numeric_tensor_split=max(r[2]["split"] for r in rows),
        analytic_z_agreement=max(r[1]["z_agreement"] for r in rows),
        numeric_z_agreement=max(r[2]["z_agreement"] for r in rows),
        background_residual_max=max(r[1]["background_norm"] for r in rows),
        surface_density_max=max(abs(r[1]["inner_density"]) for r in rows))


def sequential_flux(I,O,ys,th,data,point_at,worldtube,w,m):
    """Two first-derivative passes; use the same rule as the assembled Z rows."""
    @lru_cache(None)
    def znode(side,i,j):
        a=(I,O)[side]
        z=np.zeros((3,N),complex)
        z[0,:a.shape[2]]=a[i,j]
        for p,c in wide_rule(i,len(ys[side]),ys[side][1]-ys[side][0],1):
            z[1,:a.shape[2]]+=c*a[p,j]
        for q,c in wide_rule(j,len(th),th[1]-th[0],1):
            z[2,:a.shape[2]]+=c*a[i,q]
        shape=worldtube(th[j])[0]
        p=point_at(side,i,j)
        h,dh=expand_trace(z[:,:M],w,m)
        dh[2]-=shape[1]*dh[1]
        return lorenz(p.g,p.dg,h,dh)
    rows=[]
    for j in range(3,len(th)-3):
        t=th[j];shape=worldtube(t)[0]
        vals=[]
        target=[]
        for side in (0,1):
            n=len(ys[side])
            i=n-1 if side==0 else 0
            p=point_at(side,i,j)
            z=znode(side,i,j)
            zy=sum(c*znode(side,k,j) for k,c in wide_rule(i,n,ys[side][1]-ys[side][0],1))
            zt=sum(c*znode(side,i,k) for k,c in wide_rule(j,len(th),th[1]-th[0],1))
            dz=np.array([-1j*w*z,zy,zt-shape[1]*zy,1j*m*z])
            cz=dz-np.einsum("dab,d->ab",p.G,z)
            k=np.array([0.,1.,-shape[1],0.])
            nu=p.inv@k/np.sqrt((k@p.inv@k).real)
            Q=(cz+cz.T-p.g*np.sum(p.inv*cz))/2
            vals.append((z,nu@cz,nu@Q))
            target.append(flux_jet(p,data(side,0.,t),shape,w,m)["J"])
        dz,J,Q=[b-a for a,b in zip(*vals)]
        rows.append((t,dz,J,2*Q-J,J-(target[1]-target[0])))
    mid=rows[len(rows)//2]
    return dict(sequential_sample_count=len(rows),sequential_J_max=maxnorm([r[2] for r in rows]),
                sequential_J_error_max=maxnorm([r[4] for r in rows]),
                sequential_Z_jump=maxnorm([r[1] for r in rows]),
                sequential_tangent_defect=maxnorm([r[3] for r in rows]),
                sequential_midpoint_error=norm(mid[4]),
                sequential_midpoint_J=[mid[2].real.tolist(),mid[2].imag.tolist()])


def normal_projection_audit(n,th,data,point_at,worldtube,w,m):
    """Independent normal constraint projection in a shared surface basis."""
    rows=[]
    for j in range(2,n-2):
        t=th[j];shape=worldtube(t)[0];dx=shape[1]
        tangent=np.array([[1.,0.,0.,0.],[0.,dx,1.,0.],[0.,0.,0.,1.]])
        sides=[]
        for side in (0,1):
            pt=point_at(side,n-1 if side==0 else 0,j)
            v=physical(data(side,0.,t),dx,shape[2])
            h,dh,ddh=expand(fields(v)[0],w,m)
            g,dg,ddg=pt.g,pt.dg,pt.ddg
            k=np.array([0.,1.,-dx,0.])
            inv=pt.inv;nu=inv@k/np.sqrt((k@inv@k).real)
            dn=-inv@h@nu+.5*nu*(nu@h@nu)
            G=old.einstein(g,dg,ddg)
            dG,_=old.linear_gravity(g,dg,ddg,h,dh,ddh)
            E=symmetric(pt.apply(v,w,m)[0][:M])
            F=G-8*np.pi*pt.bg.stress(pt.x)
            def linear(P,dP):
                z=nu@dP+dn@P
                return np.r_[tangent@z,z@nu+nu@P@dn]
            def raw(P):
                z=nu@P
                return np.r_[tangent@z,z@nu]
            def nonlinear(lam):
                gg=g+lam*h;ii=np.linalg.inv(gg)
                nn=ii@k/np.sqrt(k@ii@k)
                P=old.einstein(gg,dg+lam*dh,ddg+lam*ddh)
                z=nn@P
                return np.r_[tangent@z,z@nn]
            a=linear(G,dG)
            f=linear(F,E)
            q=(nonlinear(1e-5)-nonlinear(-1e-5))/(2e-5)
            sides.append(dict(geometry=a,total=f,raw_geometry=raw(dG),raw_total=raw(E),
                              nonlinear=q,nonlinear_error=norm(q-a),traction=linear(G-F,dG-E)))
        jump={k:sides[1][k]-sides[0][k] for k in ("geometry","total","raw_geometry","raw_total","nonlinear","traction")}
        jump["nonlinear_error"]=max(v["nonlinear_error"] for v in sides)
        rows.append(jump)
    return dict(n=n,samples=len(rows),**{key+"_jump_max":maxnorm([r[key] for r in rows])
             for key in ("geometry","total","raw_geometry","raw_total","nonlinear","traction")},
             max_nonlinear_differential_error=max(r["nonlinear_error"] for r in rows))


def solve(bg,n,w,m,mode,cache,order=2,audit_only=False):
    rule=wide_rule if order==4 else axis_rule
    chart_jump=mode!="common"
    inner, outer = Layer(bg), Layer(bg,vacuum=True)
    ys = (np.linspace(-.18,0.,n),np.linspace(0.,.20,n))
    th = np.linspace(*THETA_RANGE,n)
    nt = th[1]-th[0]
    ids = (np.arange(n*n*N).reshape(n,n,N),
           (n*n*N+np.arange(n*n*M)).reshape(n,n,M))
    size = n*n*(N+M)
    coo = ([],[],[])
    rhs, exact = (np.zeros(size,complex) for _ in range(2))

    def add(rows,cols,values):
        coo[0].extend(np.repeat(rows,len(cols)))
        coo[1].extend(np.tile(cols,len(rows)))
        coo[2].extend(values.ravel())

    @lru_cache(None)
    def worldtube(t):
        shape = surface(bg,t)
        point = Point(outer,np.array([shape[0],t]),STEP)
        g, dg = flatten(point.g,point.dg,shape)
        return shape,g,dg

    def point_at(side,i,j):
        key=("point",side,i,j)
        if key not in cache:
            model=inner if side==0 else outer
            cls=NormalizedPoint if side==0 else Point
            cache[key]=cls(model,np.array([worldtube(th[j])[0][0]+ys[side][i],th[j]]),STEP)
        return cache[key]

    @lru_cache(None)
    def trace_polynomial(t):
        shape,g,dg = worldtube(t)
        theta = np.pi*(t-THETA_RANGE[0])/(THETA_RANGE[1]-THETA_RANGE[0])
        direction = np.array([.08+.015j,-.04,.025-.01j,.06])
        a = np.sin(theta)**4*direction
        ap = 4*np.sin(theta)**3*np.cos(theta)*np.pi/np.diff(THETA_RANGE)[0]*direction
        dv = np.zeros((4,4),complex)
        dv[NORMAL] = a
        ddv = np.zeros((4,4,4),complex)
        ddv[NORMAL] = ddv[:,NORMAL] = np.array([-1j*w*a,0*a,ap,1j*m*a])
        h = dv@g+g@dv.T
        dh = np.array([np.einsum("i,iab->ab",dv[k],dg)+ddv[k]@g+g@ddv[k].T
                       +dv@dg[k]+dg[k]@dv.T for k in range(4)])
        b = -np.linalg.solve(g,lorenz(g,dg,h,dh))/np.linalg.inv(g)[NORMAL,NORMAL]
        dh[NORMAL,NORMAL,:] += g@b
        dh[NORMAL,:,NORMAL] += g@b
        z = np.array([h[SPACETIME],dh[1][SPACETIME],dh[2][SPACETIME]])
        checks = tube_rows(g,dg,z,w,m)
        if max(abs(np.r_[checks[:6],checks[10:]]))>1e-11:
            raise ValueError("analytic relative chart jet")
        return np.asarray(unpull(h,dh,shape))

    @lru_cache(None)
    def exterior_correction(y,t):
        # Smooth bulk interpolation of the independent surface chart jet.
        # Radial differentiation of the extension is exact.
        step = 5e-4
        samples = np.array([trace_polynomial(t+k*step) for k in (-2,-1,0,1,2)])
        q0 = samples[2]
        q1 = np.einsum("k,kij->ij",old.D1,samples)/step
        q2 = np.einsum("k,kij->ij",old.D2,samples)/step**2
        return np.array([q0[0]+y*q0[1],q0[1],q0[2]+y*q1[1],np.zeros(M),q1[1],q1[2]+y*q2[1]])

    @lru_cache(None)
    def quadratic(t):
        shape=worldtube(t)[0]
        pt=Point(outer,np.array([shape[0],t]),STEP)
        z=pad(exterior_correction(0.,t))
        j=flux_jet(pt,z,shape,w,m)
        v=-j["J"]/np.sqrt(j["s"])
        k=j["k"]
        B=(np.outer(k,v)+np.outer(v,k))/j["s"]
        check=np.zeros((6,N),complex);check[3,:M]=B[SPACETIME]
        assert norm(flux_jet(pt,check,shape,w,m)["J"]+j["J"])<1e-10
        return B[SPACETIME]

    @lru_cache(None)
    def quadratic_jet(t):
        step=.002
        samples=np.array([quadratic(t+k*step) for k in (-2,-1,0,1,2)])
        return samples[2],old.D1@samples/step,old.D2@samples/step**2

    def data(side,y,t):
        z = trial(y,t)
        if chart_jump and side==1:
            z[:,:M] += exterior_correction(y,t)
            if mode=="matched":
                B,Bt,Btt=quadratic_jet(t)
                z[:,:M] += np.array([y*y*B/2,y*B,y*y*Bt/2,B,y*Bt,y*y*Btt/2])
        return z

    if audit_only:
        return dict(mode=mode,**normal_projection_audit(n,th,data,point_at,worldtube,w,m))

    def flat_jet(z, shape):
        h, dh = expand_trace(z,w,m)
        # z is already in flattened derivative coordinates, while its
        # tensor components are in the original chart.
        dh[2] -= shape[1]*dh[1]
        flat, derivatives = flatten(h,dh,shape)
        return np.array([flat[SPACETIME],derivatives[1][SPACETIME],derivatives[2][SPACETIME]])

    interfaces = []
    for j,t in enumerate(th[1:-1],1):
        shape,g,dg = worldtube(t)
        a = np.array([tube_rows(g,dg,flat_jet(e.reshape(3,M),shape),w,m) for e in np.eye(3*M)]).T
        a = a.reshape(20,3,M)
        local = np.column_stack((a[:,0,:],a[:,1,:]))
        sv = np.linalg.svd(local/np.linalg.norm(local,axis=1)[:,None],compute_uv=False)
        # At continuous values the six normal tangential derivatives
        # and four normal-index derivatives are all recovered.
        base = flat_jet(data(0,0.,t)[:3,:M]-data(1,0.,t)[:3,:M],shape)
        target = tube_rows(g,dg,base,w,m)
        independent = direct_delta(g,dg,*expand_trace(base,w,m))
        if max(abs(np.r_[target[:6],target[10:]])) > 3e-8:
            raise ValueError(("manufactured geometry and Lorenz jump",t,target))
        if max(abs(np.r_[target[:6],target[10:16]]-independent)) > 1e-8:
            raise ValueError("nonlinear geometry differential mismatch")
        # Exact common-chart equivalence using the same discrete tangential stencils.
        if not chart_jump:
            target = np.zeros(20,complex)
        else:
            # Set all 12 geometric and four gauge jumps to zero exactly.
            target = np.r_[np.zeros(6),target[6:10],np.zeros(10)]
        interface_rows = np.r_[ids[0][-1,j,:M],ids[1][0,j]]
        rhs[interface_rows] = target
        for side in (0,1):
            ii = n-1 if side==0 else 0
            sign = 1 if side==0 else -1
            add(interface_rows,ids[side][ii,j,:M],sign*a[:,0])
            for k,b in rule(ii,n,ys[side][1]-ys[side][0],1):
                add(interface_rows,ids[side][k,j,:M],sign*b*a[:,1])
            for k,b in rule(j,n,nt,1):
                add(interface_rows,ids[side][ii,k,:M],sign*b*a[:,2])
        principal = np.linalg.inv(g)[1:3,1:3]
        interfaces.append((a,base,target,sv[-1],np.linalg.det(principal),g,dg,shape))

    for side, model in enumerate((inner,outer)):
        inside = side==0
        dr = ys[side][1]-ys[side][0]
        tube = n-1 if inside else 0
        far = 0 if inside else n-1
        for i,y in enumerate(ys[side]):
            for j,t in enumerate(th):
                ix = ids[side][i,j]
                z = data(side,y,t)
                exact[ix] = z[0,:len(ix)]
                if i==far or j in (0,n-1):
                    add(ix,ix,np.eye(len(ix)))
                    rhs[ix] = exact[ix]
                    continue
                if i==tube and not inside:
                    continue
                kind = "surface" if i==tube else "fluid" if inside else "vacuum"
                if i==tube:
                    ix = ix[M:]
                x,dx,dxx = worldtube(t)[0]
                point=point_at(side,i,j)
                key=("coefficient",side,i,j)
                if key not in cache:
                    cache[key]=jet_blocks(point,dx,dxx,w,m,kind)
                coef=cache[key]
                rhs[ix] = evaluations(point,physical(z,dx,dxx),w,m,kind)
                for k,(a,b) in enumerate(DERIV):
                    for ii,aa in rule(i,n,dr,a):
                        for jj,bb in rule(j,n,nt,b):
                            add(ix,ids[side][ii,jj],aa*bb*coef[k])

    A = coo_matrix((coo[2],coo[:2]),shape=(size,size)).tocsc()
    A.eliminate_zeros()
    lu = splu(A)
    solution = lu.solve(rhs)
    I,O = solution[ids[0]],solution[ids[1]]
    actual = I[-1,:,:M]-O[0]
    dq, dk, dz, derived = [],[],[],[]
    radial = (sum(v*I[k,:,:M] for k,v in rule(n-1,n,ys[0][1]-ys[0][0],1))
              - sum(v*O[k] for k,v in rule(0,n,ys[1][1]-ys[1][0],1)))
    for j, (_,target,_,_,_,g,dg,shape) in enumerate(interfaces,1):
        angular = sum(v*actual[k] for k,v in rule(j,n,nt,1))
        z = flat_jet(np.array([actual[j],radial[j],angular]),shape)
        physical_delta = direct_delta(g,dg,*expand_trace(z,w,m))
        dq.append(np.max(abs(physical_delta[:6])))
        dk.append(np.max(abs(physical_delta[6:])))
        dz.append(np.max(abs(tube_rows(g,dg,z,w,m)[16:])))
        derived.append(z[1]-target[1])
    metric_pulse = np.zeros(size,complex)
    metric_pulse[ids[1][-1,1:-1,0]] = np.sin(np.linspace(0,np.pi,n))[1:-1]**2
    response = lu.solve(metric_pulse)[ids[0][:,:,M:]]
    diagnostic=flux_diagnostic(I,O,ys,th,data,point_at,worldtube,w,m)
    if order==4:
        diagnostic.update(sequential_flux(I,O,ys,th,data,point_at,worldtube,w,m))
    return dict(n=n,m=m,w=[w.real,w.imag],mode=mode,chart_jump=chart_jump,unknowns=size,
                flux=diagnostic,
                algebraic_residual=relative(A@solution,rhs),sample_defect=relative(A@exact,rhs),
                min_interface_singular=float(min(r[3] for r in interfaces)),
                min_meridional_inverse_determinant=float(min(r[4] for r in interfaces)),
                induced_jump=float(max(dq)),extrinsic_jump=float(max(dk)),lorenz_jump=float(max(dz)),
                coordinate_value_jump=float(np.max(abs(actual[1:-1]))),
                coordinate_derivative_jump=float(np.max(abs(radial[1:-1]))),
                flat_derivative_jump_error=float(np.max(np.abs(derived))),
                metric_inside_relative=relative(I[:,:,:M],exact[ids[0][:,:,:M]]),
                metric_outside_relative=relative(O,exact[ids[1]]),
                displacement_relative=relative(I[:,:,M:],exact[ids[0][:,:,M:]]),
                exterior_drive_fluid_response=float(np.linalg.norm(response)/np.sqrt(response.size)))


def main(packets,output,name,order=2,levels=(9,13,17),audit_only=False):
    bg=old.load_packet(packets,name)
    runs=[]
    for n in levels:
        cache={}
        for mode in ("common","relative","matched"):
            r=solve(bg,n,FREQ,2,mode,cache,order,audit_only)
            runs.append(r)
            if audit_only:
                print(name,n,mode,r,flush=True)
                continue
            print(name,n,mode,{k:r["flux"][k] for k in ("analytic_J_max","numeric_J_max","wide_J_max",
                "numeric_J_error_max","wide_J_error_max","analytic_normal_E","analytic_normal_D",
                "analytic_flux_identity","numeric_flux_identity","midpoint_J_error","midpoint_wide_error")},flush=True)
    result=dict(packet=name,packet_sha256=bg.manifest["packet_sha256"],runs=runs)
    if order==4: result["assembly_stencil_order"]=4
    if audit_only: result["analytic_surface_projection_only"]=True
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path)
    p.add_argument("packet",choices=("id_BU0_401","id_BU8_401"))
    p.add_argument("--order",type=int,choices=(2,4),default=2)
    p.add_argument("--levels",nargs="+",type=int,default=(9,13,17))
    p.add_argument("--analytic-audit",action="store_true")
    a=p.parse_args()
    if any(n<9 or n%2==0 for n in a.levels): p.error("odd grid levels >=9 required")
    main(a.packets,a.output,a.packet,a.order,a.levels,a.analytic_audit)
