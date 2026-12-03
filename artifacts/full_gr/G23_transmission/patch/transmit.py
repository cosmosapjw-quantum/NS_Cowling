"""Coupled finite 2D fluid/vacuum transmission on the actual oblate surface."""
import argparse
from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"G23_global/interior_patch"))
from patch import DERIV, N, Point, expand, fields, manufactured, old

sys.path.insert(0, str(HERE.parent/"junction"))
from trace_rank import adm_delta, flatten, geometry, symmetric

M = 10
STEP = .0025
FREQ = .73+.5j


class Layer(old.Background):
    """Common metric, signed analytic continuation of the fluid-side EOS jets."""
    def __init__(self, bg, vacuum=False):
        super().__init__(bg)
        self.vacuum = vacuum

    @lru_cache(maxsize=8192)
    def cached_fields(self, x):
        r,t = x
        g0 = self.bg.metric_mass_units(r*self.bg.re,t)
        scale = np.diag([1,1,1/self.bg.re,1/self.bg.re])
        g = scale@g0@scale
        if self.vacuum:
            drag = -g[0,3]/g[3,3]
            u = np.array([1.,0.,0.,drag])
            return g,0.,0.,u/np.sqrt(-u@g@u)
        u = np.array([1.,0.,0.,self.O])
        H = float(self.bg.enthalpy_at(r/(1+r),np.cos(t))[0])
        n = np.expm1(H)/(2*self.K)
        return g,n,self.K*n*n,u/np.sqrt(-u@g@u)


class NormalizedPoint(Point):
    """Regular Euler residual from a_b + P_b^a H_,a before multiplication by w."""
    def __init__(self,bg,x,step):
        super().__init__(bg,x,step)
        h = 1+2*bg.K*self.n
        self.dH = 2*bg.K*self.dn/h
        self.ddH = 2*bg.K*self.ddn/h-np.outer(self.dH,self.dH)
        self.chi = 1-1/h
        self.dchi = self.dH/h

    def regular_euler(self,data,W,m):
        g,dg,ddg = self.g,self.dg,self.ddg
        u,du,ddu = self.u,self.du,self.ddu
        inv,dinv,G = self.inv,self.dinv,self.G
        hj,xj = fields(data)
        h,dh,_ = expand(hj,W,m)
        xi,dxi,ddxi = expand(xj,W,m)
        H = h+np.einsum("a,aij->ij",xi,dg)+dxi@g+g@dxi.T
        P = inv+np.outer(u,u)
        UU = u@H@u
        D = -.5*np.sum(P*H)
        delta_u = u*UU/2-xi@du+u@dxi
        ddU = np.empty((4,4),complex)
        ddelta_H = np.empty(4,complex)
        for k in range(4):
            Hk = (dh[k]+np.einsum("a,aij->ij",dxi[k],dg)+np.einsum("a,aij->ij",xi,ddg[k])
                  +ddxi[k]@g+dxi@dg[k]+dg[k]@dxi.T+g@ddxi[k].T)
            Pk = dinv[k]+np.outer(du[k],u)+np.outer(u,du[k])
            Dk = -.5*np.sum(Pk*H+P*Hk)
            UUk = 2*du[k]@H@u+u@Hk@u
            ddU[k] = (du[k]*UU/2+u*UUk/2-dxi[k]@du-xi@ddu[k]
                       +du[k]@dxi+u@ddxi[k])
            ddelta_H[k] = self.dchi[k]*D+self.chi*Dk-dxi[k]@self.dH-xi@self.ddH[k]
        uc = g@u
        delta_uc = h@u+g@delta_u
        inv_delta = -inv@h@inv
        conn = (dh.transpose(0,2,1)+dh.transpose(2,0,1)-dh.transpose(1,2,0))/2
        base = (dg.transpose(0,2,1)+dg.transpose(2,0,1)-dg.transpose(1,2,0))/2
        C = np.einsum("ae,bce->abc",inv,conn)+np.einsum("ae,bce->abc",inv_delta,base)
        accel = u@du+np.einsum("cab,a,b->c",G,u,u)
        delta_accel = (delta_u@du+u@ddU+np.einsum("cab,a,b->c",C,u,u)
                       +2*np.einsum("cab,a,b->c",G,u,delta_u))
        delta_proj = np.outer(delta_uc,u)+np.outer(uc,delta_u)
        Euler = (h@accel+g@delta_accel+delta_proj@self.dH
                 +ddelta_H+uc*(u@ddelta_H))
        return Euler[1:], self.chi*D


def physical(jet,dx,dxx):
    """Convert jets at fixed y=x-X(theta) to derivatives at fixed x."""
    f,fy,ft,fyy,fyt,ftt = jet
    return np.array([f,fy,ft-dx*fy,fyy,fyt-dx*fyy,
                     ftt-2*dx*fyt+dx*dx*fyy-dxx*fy])


def surface(bg,theta):
    x = bg.surface_root(np.cos(theta))/bg.re
    h = .002
    nodes = np.array([-2,-1,0,1,2])
    roots = np.array([bg.surface_root(np.cos(theta+i*h))/bg.re for i in nodes])
    return x,old.D1@roots/h,old.D2@roots/h**2


def evaluations(point,jet,W,m,kind):
    if kind == "vacuum":
        return point.apply(jet,W,m)[1][:M]
    fluid, _ = point.regular_euler(jet,W,m)
    if kind == "surface":
        return fluid
    return np.r_[point.apply(jet,W,m)[1][:M],fluid]


def jet_blocks(point,dx,dxx,W,m,kind):
    n = M if kind=="vacuum" else N
    rows = 3 if kind=="surface" else n
    coef = np.empty((6,rows,n),complex)
    for a in range(6):
        for b in range(n):
            jet = np.zeros((6,N),complex)
            jet[a,b] = 1
            coef[a,:,b] = evaluations(point,physical(jet,dx,dxx),W,m,kind)
    return coef


def axis_rule(index,n,spacing,derivative):
    if derivative == 0:
        return [(index,1.)]
    if index == 0:
        local = np.arange(derivative+2)
    elif index == n-1:
        local = np.arange(n-derivative-2,n)
    else:
        local = np.arange(index-1,index+2)
    offset = local-index
    A = np.array([offset**k for k in range(len(local))],float)
    rhs = np.zeros(len(local))
    rhs[derivative] = (1 if derivative==1 else 2)/spacing**derivative
    return list(zip(local,np.linalg.solve(A,rhs)))


def trial(y,theta):
    # One analytic coordinate metric across both sides. Displacement interior only.
    return manufactured(np.array([y+.41,theta]))


def relative(x,y):
    return float(np.linalg.norm(x-y)/max(np.linalg.norm(y),1e-30))


def solve(bg,n,m,W):
    inner,outer = Layer(bg),Layer(bg,vacuum=True)
    yi = np.linspace(-.18,0.,n)
    yo = np.linspace(0.,.20,n)
    th = np.linspace(.62,1.13,n)
    dt = th[1]-th[0]
    shape = [surface(bg,t) for t in th]
    ni = n*n*N
    ids_i = np.arange(ni).reshape(n,n,N)
    ids_o = (ni+np.arange(n*n*M)).reshape(n,n,M)
    size = ni+n*n*M
    rows,cols,vals = [],[],[]
    rhs = np.zeros(size,complex)
    exact = np.zeros(size,complex)

    def add(r,c,v):
        rows.extend(np.repeat(r,len(c)))
        cols.extend(np.tile(c,len(r)))
        vals.extend(v.ravel())

    for is_inside, ys, ids, model in ((True,yi,ids_i,inner),(False,yo,ids_o,outer)):
        dy = ys[1]-ys[0]
        interface = n-1 if is_inside else 0
        far = 0 if is_inside else n-1
        for i,y in enumerate(ys):
            for j,t in enumerate(th):
                ix = ids[i,j]
                z = trial(y,t)
                exact[ix] = z[0,:len(ix)]
                if i==far or j in (0,n-1):
                    add(ix,ix,np.eye(len(ix)))
                    rhs[ix] = exact[ix]
                    continue
                if i==interface and not is_inside:
                    # Shared radial derivative gives normal derivative continuity
                    # when values and tangential derivatives agree.
                    for iy,w in axis_rule(n-1,n,yi[1]-yi[0],1):
                        add(ix,ids_i[iy,j,:M],w*np.eye(M))
                    for iy,w in axis_rule(0,n,yo[1]-yo[0],1):
                        add(ix,ids_o[iy,j],-w*np.eye(M))
                    continue
                if i==interface:
                    add(ix[:M],ix[:M],np.eye(M))
                    add(ix[:M],ids_o[0,j],-np.eye(M))
                    ix = ix[M:]
                x,dx,dxx = shape[j]
                X = np.array([x+y,t])
                kind = "surface" if i==interface else "fluid" if is_inside else "vacuum"
                point_class = NormalizedPoint if is_inside else Point
                point = point_class(model,X,STEP)
                coef = jet_blocks(point,dx,dxx,W,m,kind)
                rhs[ix] = evaluations(point,physical(z,dx,dxx),W,m,kind)
                for k,(a,b) in enumerate(DERIV):
                    for iy,w in axis_rule(i,n,dy,a):
                        for jt,v in axis_rule(j,n,dt,b):
                            add(ix,ids[iy,jt],w*v*coef[k])
    A = coo_matrix((vals,(rows,cols)),shape=(size,size)).tocsc()
    A.eliminate_zeros()
    lu = splu(A)
    sol = lu.solve(rhs)
    if not np.isfinite(sol).all():
        raise ValueError("nonfinite transmission solve")
    U = sol[ids_i]
    V = sol[ids_o]
    jump = U[-1,:,:M]-V[0]
    normals = (sum(w*U[k,:,:M] for k,w in axis_rule(n-1,n,yi[1]-yi[0],1))
                -sum(w*V[k] for k,w in axis_rule(0,n,yo[1]-yo[0],1)))
    dq = []
    dK = []
    for j,theta in enumerate(th[1:-1],1):
        x,dx,dxx = shape[j]
        point = Point(outer,np.array([x,theta]),STEP)
        g,dg = flatten(point.g,point.dg,shape[j])
        h = symmetric(jump[j])
        angular = sum(w*jump[k] for k,w in axis_rule(j,n,dt,1))
        dh = np.array([-1j*W*h,symmetric(normals[j]),
                       symmetric(angular-dx*normals[j]),1j*m*h])
        h,dh = flatten(h,dh,shape[j])
        match = adm_delta(geometry(g,dg),h,dh)
        dq.append(np.linalg.norm(match[:6]))
        dK.append(np.linalg.norm(match[6:]))
    # Independent applied-row check: finite differences of the manufactured
    # field itself at one point, followed by the local differential operator.
    i=j=n//2
    x,dx,dxx=shape[j]
    dy=yi[1]-yi[0]
    stencil_jet=np.array([
        sum(w*v*trial(yi[iy],th[jt])[0] for iy,w in axis_rule(i,n,dy,a)
            for jt,v in axis_rule(j,n,dt,b)) for a,b in DERIV])
    point=NormalizedPoint(inner,np.array([x+yi[i],th[j]]),STEP)
    reference=evaluations(point,physical(stencil_jet,dx,dxx),W,m,"fluid")
    assembled=A[ids_i[i,j]]@exact
    assembly_check=relative(assembled,reference)
    if assembly_check>1.e-9:
        raise ValueError("mismatch between assembled row and direct stencil")
    # Two imposed drives isolate the off-diagonal response of the joined system.
    envelope=np.sin(np.pi*(th-th[0])/(th[-1]-th[0]))**2
    metric_drive=np.zeros(size,complex)
    metric_drive[ids_o[-1,:,0]]=envelope
    fluid_drive=np.zeros(size,complex)
    fluid_drive[ids_i[n//2,1:-1,M]]=envelope[1:-1]
    propagated=lu.solve(np.column_stack((metric_drive,fluid_drive)))
    rms=lambda v:float(np.linalg.norm(v)/np.sqrt(v.size))
    response=dict(exterior_metric_drive_to_interior_h_rms=rms(propagated[ids_i[:,:,:M],0]),
                  exterior_metric_drive_to_interior_xi_rms=rms(propagated[ids_i[:,:,M:],0]),
                  interior_radial_euler_drive_to_exterior_h_rms=rms(propagated[ids_o,1]))
    residual = A@sol-rhs
    return dict(n=n,m=m,frequency=[W.real,W.imag],unknowns=size,nnz=A.nnz,
        initial_sample_defect=relative(A@exact,rhs), algebraic_residual=relative(A@sol,rhs),
        metric_inside_relative=relative(U[:,:,:M],exact[ids_i[:,:,:M]]),
        metric_outside_relative=relative(V,exact[ids_o]),
        displacement_relative=relative(U[:,:,M:],exact[ids_i[:,:,M:]]),
        surface_displacement_relative=relative(U[-1,:,M:],exact[ids_i[-1,:,M:]]),
        trace_jump_abs=float(np.max(np.abs(jump))),
        normal_coordinate_jump_abs=float(np.max(np.abs(normals[1:-1]))),
        surface_regular_euler_abs=float(np.max(np.abs(residual[ids_i[-1,1:-1,M:]]))),
        induced_metric_jump_abs=float(max(dq)),extrinsic_curvature_jump_abs=float(max(dK)),
        independent_assembled_row_relative=assembly_check,response=response,
        min_surface_x=float(min(q[0] for q in shape)),max_surface_x=float(max(q[0] for q in shape)))


def check_euler(bg,W,m):
    inner = Layer(bg)
    t=.86
    x,dx,dxx=surface(bg,t)
    result=[]
    for y in (-.10,-.03,-.01,-.003,-.001,0.):
        p=NormalizedPoint(inner,np.array([x+y,t]),STEP)
        jet=physical(trial(y,t),dx,dxx)
        norm,delta_h=p.regular_euler(jet,W,m)
        original=p.apply(jet,W,m)[0][M:]
        # On the numeric background F/w differs by terms proportional to
        # the residual of the equilibrium and stencil differentiation.
        w=float((p.n+2*p.p).real)
        error=relative(original/w,norm) if y<0 else None
        result.append(dict(y=y,w=w,lagrangian_log_enthalpy_abs=float(abs(delta_h)),
                           euler_norm=float(np.linalg.norm(norm)),original_vs_normalized_rel=error))
    return result


def main(packets,output):
    rows=[]
    for name in ("id_BU0_401","id_BU8_401"):
        bg=old.load_packet(packets,name)
        checks=check_euler(bg,FREQ,2)
        runs=[]
        for n in (5,9,13):
            row=solve(bg,n,2,FREQ)
            print(name,row,flush=True)
            runs.append(row)
        rows.append(dict(packet=name,checks=checks,runs=runs))
    output.write_text(json.dumps(dict(
        scope="manufactured finite interior/vacuum transmission with shared-coordinate C1 metric traces and regularized Euler surface rows",
        spatial_coordinate="y=x-X(theta), x=isotropic radius divided by equatorial radius",
        time="W=omega*r_e/c; phase exp(im phi-iWt')",rows=rows),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    main(a.packets,a.output)
