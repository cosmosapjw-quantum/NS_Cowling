"""Direct l=1 polar tensor reduction in canonical -+++ convention.
Derive bulk Einstein components at theta=pi/4 without importing l>=2 RW rows.
"""
import sympy as S
from itertools import product
r,t,th,ph=S.symbols('r t th ph',real=True)
s=S.symbols('s')
A,B,a,b,c=[S.Function(k)(r) for k in ('A','B','a','b','c')]
g=S.diag(-A,B,r*r,r*r*S.sin(th)**2)
h=S.zeros(4)
h[0,0]=-A*a*S.cos(th);h[0,1]=h[1,0]=s*b*S.cos(th);h[1,1]=B*c*S.cos(th)
X=(t,r,th,ph)
def diff(x,i,pert=False):
    return (s*x if pert else S.Integer(0)) if i==0 else S.diff(x,X[i])
def jets(m,pert):
    return [m,[m.applyfunc(lambda x:diff(x,k,pert)) for k in range(4)],
            [[m.applyfunc(lambda x:diff(diff(x,i,pert),j,pert)) for j in range(4)] for i in range(4)]]
def simplify(x):return S.factor(x)
G,D,DD=jets(g,False);H,E,EE=jets(h,True)
sub={th:S.pi/4}
def at(m):return m.subs(sub)
G=at(G);H=at(H)
D=list(map(at,D));E=list(map(at,E))
DD=[[at(x) for x in z] for z in DD];EE=[[at(x) for x in z] for z in EE]
I=G.inv();J=-I*H*I
I1=[-I*x*I for x in D];J1=[-I1[k]*H*I-I*E[k]*I-I*H*I1[k] for k in range(4)]
ind=range(4)
def C(D,a,b,c):return D[b][a,c]+D[c][a,b]-D[a][b,c]
def C1(DD,k,a,b,c):return DD[k][b][a,c]+DD[k][c][a,b]-DD[k][a][b,c]
Ga={};dGa={};G1={};dG1={}
for i,j,k in product(ind,repeat=3):
    Ga[i,j,k]=simplify(sum(I[i,l]*C(D,l,j,k) for l in ind)/2)
    dGa[i,j,k]=simplify(sum(J[i,l]*C(D,l,j,k)+I[i,l]*C(E,l,j,k) for l in ind)/2)
    for m in ind:
        G1[m,i,j,k]=simplify(sum(I1[m][i,l]*C(D,l,j,k)+I[i,l]*C1(DD,m,l,j,k) for l in ind)/2)
        dG1[m,i,j,k]=simplify(sum(J1[m][i,l]*C(D,l,j,k)+J[i,l]*C1(DD,m,l,j,k)+I1[m][i,l]*C(E,l,j,k)+I[i,l]*C1(EE,m,l,j,k) for l in ind)/2)
R=S.zeros(4);dR=S.zeros(4)
for i,j in product(ind,repeat=2):
    R[i,j]=simplify(sum(G1[k,k,i,j]-G1[j,k,i,k] for k in ind)+sum(Ga[k,k,l]*Ga[l,i,j]-Ga[k,j,l]*Ga[l,i,k] for k,l in product(ind,repeat=2)))
    dR[i,j]=simplify(sum(dG1[k,k,i,j]-dG1[j,k,i,k] for k in ind)+sum(dGa[k,k,l]*Ga[l,i,j]+Ga[k,k,l]*dGa[l,i,j]-dGa[k,j,l]*Ga[l,i,k]-Ga[k,j,l]*dGa[l,i,k] for k,l in product(ind,repeat=2)))
dMix=I*dR+J*R
dEin=dMix-S.eye(4)*S.trace(dMix)/2
g0,L,gp,Lp=S.symbols('g L gp Lp',real=True);AA,BB=S.symbols('A B',positive=True)
pp,ee,dp,de,u,v=S.symbols('p e dp de u v')
# Mixed T^a_b=H u^a u_b+p delta^a_b. Y=1/sqrt2, dY=-1/sqrt2.
dT=S.zeros(4);H0=ee+pp
dT[0,0]=-de/S.sqrt(2)
for k in (1,2,3):dT[k,k]=dp/S.sqrt(2)
dT[0,1]=H0*s*(BB*u+b)/AA/S.sqrt(2);dT[1,0]=-H0*s*u/S.sqrt(2)
dT[0,2]=-H0*s*r*v/AA/S.sqrt(2);dT[2,0]=H0*s*v/r/S.sqrt(2)
ss={S.diff(A,r,2):AA*(2*gp+4*g0*g0),S.diff(B,r,2):BB*(2*Lp+4*L*L),S.diff(A,r):2*g0*AA,S.diff(B,r):2*L*BB,A:AA,B:BB}
m=S.symbols('m')
# on-shell TOV relations in symbolic g,L; eliminate gp via angular Einstein background
gp_on=8*S.pi*BB*pp-g0*g0+g0*L-(g0-L)/r
for i,j in [(0,0),(0,1),(1,0),(0,2),(2,0),(1,1),(1,2),(2,1),(2,2),(3,3)]:
    z=(dEin[i,j].subs(ss,simultaneous=True)-8*S.pi*dT[i,j])*S.sqrt(2)
    z=simplify(z.subs(gp,gp_on))
    print(i,j,z,flush=True)
