#include <cmath>
#include <algorithm>
#include <cstddef>
extern "C" int rkte_helm_eval(int nx,int deg,const double* x,const double* c,double n,double s,double Y,double* out) {
 if(!(n>0.) || !(Y>=.02-1e-10 && Y<=.13+1e-10) || !(s>=0.)) return 1;
 double v=std::log(n),z=(Y-.075)/.04;
 if(v<x[0]-1e-10 || v>x[nx-1]+1e-10) return 2;
 int j=int(std::upper_bound(x,x+nx,v)-x)-1;
 j=std::max(0,std::min(j,nx-2));
 double h=v-x[j],a[3]={},b[3]={},d[3]={};
 int stride=deg+1;
 for(int i=0;i<3;i++){
  double A=0.,B=0.,D=0.;
  for(int k=deg;k>=0;k--){
   auto C=[&](int r){return c[(((r*(nx-1)+j)*3+i)*stride+k)];};
   double q=((C(0)*h+C(1))*h+C(2))*h+C(3);
   double p=(3.*C(0)*h+2.*C(1))*h+C(2);
   B=B*z+A;A=A*z+q;D=D*z+p;
  }
  a[i]=A;b[i]=B/.04;d[i]=D;
 }
 double alpha=-2*a[1]/25., beta=-4*a[2]/625.;
 if(!(alpha>0. && alpha+75.*beta>0.))return 3;
 double T=s/alpha;
 for(int i=0;i<6;i++) T-=(alpha*T+beta*T*T*T-s)/(alpha+3*beta*T*T);
 if(!(T>=0. && T<=5. && std::abs(alpha*T+beta*T*T*T-s)<1e-9)) return 4;
 double u=T*T/25.;
 out[0]=939.56535+(a[2]*u+a[1])*u+a[0]+T*s;
 out[1]=n*((d[2]*u+d[1])*u+d[0]);
 out[2]=T;out[3]=(b[2]*u+b[1])*u+b[0];
 return 0;
}
