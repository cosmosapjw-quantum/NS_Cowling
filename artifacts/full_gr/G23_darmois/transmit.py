"""Darmois and Lorenz transmission with independently chosen metric charts."""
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


def solve(bg, n, w, m, chart_jump):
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

    def data(side,y,t):
        z = trial(y,t)
        if chart_jump and side==1:
            z[:,:M] += exterior_correction(y,t)
        return z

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
            for k,b in axis_rule(ii,n,ys[side][1]-ys[side][0],1):
                add(interface_rows,ids[side][k,j,:M],sign*b*a[:,1])
            for k,b in axis_rule(j,n,nt,1):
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
                point = (NormalizedPoint if inside else Point)(model,np.array([x+y,t]),STEP)
                coef = jet_blocks(point,dx,dxx,w,m,kind)
                rhs[ix] = evaluations(point,physical(z,dx,dxx),w,m,kind)
                for k,(a,b) in enumerate(DERIV):
                    for ii,aa in axis_rule(i,n,dr,a):
                        for jj,bb in axis_rule(j,n,nt,b):
                            add(ix,ids[side][ii,jj],aa*bb*coef[k])

    A = coo_matrix((coo[2],coo[:2]),shape=(size,size)).tocsc()
    A.eliminate_zeros()
    lu = splu(A)
    solution = lu.solve(rhs)
    I,O = solution[ids[0]],solution[ids[1]]
    actual = I[-1,:,:M]-O[0]
    dq, dk, dz, derived = [],[],[],[]
    radial = (sum(v*I[k,:,:M] for k,v in axis_rule(n-1,n,ys[0][1]-ys[0][0],1))
              - sum(v*O[k] for k,v in axis_rule(0,n,ys[1][1]-ys[1][0],1)))
    for j, (_,target,_,_,_,g,dg,shape) in enumerate(interfaces,1):
        angular = sum(v*actual[k] for k,v in axis_rule(j,n,nt,1))
        z = flat_jet(np.array([actual[j],radial[j],angular]),shape)
        physical_delta = direct_delta(g,dg,*expand_trace(z,w,m))
        dq.append(np.max(abs(physical_delta[:6])))
        dk.append(np.max(abs(physical_delta[6:])))
        dz.append(np.max(abs(tube_rows(g,dg,z,w,m)[16:])))
        derived.append(z[1]-target[1])
    metric_pulse = np.zeros(size,complex)
    metric_pulse[ids[1][-1,1:-1,0]] = np.sin(np.linspace(0,np.pi,n))[1:-1]**2
    response = lu.solve(metric_pulse)[ids[0][:,:,M:]]
    return dict(n=n,m=m,w=[w.real,w.imag],chart_jump=chart_jump,unknowns=size,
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


def main(packets, output):
    rows = []
    for name in ("id_BU0_401","id_BU8_401"):
        bg = old.load_packet(packets,name)
        runs = []
        for jump in (False,True):
            for n in (5,9,13):
                r = solve(bg,n,FREQ,2,jump)
                runs.append(r)
                print(name,r,flush=True)
        for r in runs:
            if max(r[k] for k in ("induced_jump","extrinsic_jump","lorenz_jump"))>1e-7:
                raise ValueError("physical or gauge jump")
        rows.append(dict(packet=name,packet_sha256=bg.manifest["packet_sha256"],runs=runs))
    output.write_text(json.dumps(dict(scope="finite forced Darmois plus gauge transmission",rows=rows),
                                 indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path)
    p.add_argument("output",type=Path)
    a = p.parse_args()
    main(a.packets,a.output)
