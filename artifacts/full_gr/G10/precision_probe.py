"""Independent arbitrary-precision compactified collocation.
Rebuild all geometry, nodes, differentiation and linear solve in mp;
does not import binary64 matrices or outgoing IVP boundary data.
"""
import mpmath as mp
import numpy as np

def collocate_mp(ell,parity,k,x,theta,L,N,dps):
    with mp.workdps(dps):
        k=mp.mpc(str(k.real),str(k.imag));x=mp.mpf(str(x))
        b=mp.exp(mp.j*mp.mpf(str(theta)))*mp.mpf(str(L));a=x-b
        z=[(1-mp.cos(mp.pi*i/N))/2 for i in range(N+1)]
        weights=[(-1)**i*(mp.mpf(".5") if i in (0,N) else 1) for i in range(N+1)]
        D=mp.matrix(N+1)
        for i in range(N+1):
            for j in range(N+1):
                if i!=j:D[i,j]=weights[j]/weights[i]/(z[i]-z[j])
            D[i,i]=-sum(D[i,j] for j in range(N+1))
        D2=D*D;Q=mp.matrix(N+1);rhs=mp.matrix(N+1,1);Q[0,0]=1;rhs[0]=1
        n=mp.mpf((ell-1)*(ell+2))/2
        for i in range(1,N+1):
            den=a*z[i]+b;q=z[i]/den;f=1-2*q
            U=ell*(ell+1)-6*q if parity=="axial" else 2*(n*n*(n+1)+3*n*n*q+9*n*q*q+9*q**3)/(n+3*q)**2
            C1=2*z[i]-b*(2*q*q+2*mp.j*k)/f;C0=-b*b*U/(f*den*den)
            for j in range(N+1):Q[i,j]=z[i]**2*D2[i,j]+C1*D[i,j]+(C0 if i==j else 0)
            sc=mp.sqrt(sum(abs(Q[i,j])**2 for j in range(N+1)))
            for j in range(N+1):Q[i,j]/=sc
        v=mp.lu_solve(Q,rhs);A=v[N];B=-(1-2/x)/b*sum(D[N,j]*v[j] for j in range(N+1))
        return dict(state=np.array([complex(A),complex(mp.j*k*A+B)]),
             dps=dps,points=N,scale=float(L),theta=float(theta),residual=mp.nstr(mp.norm(Q*v-rhs),12),
             state_mp=[mp.nstr(A,dps-5),mp.nstr(mp.j*k*A+B,dps-5)])
