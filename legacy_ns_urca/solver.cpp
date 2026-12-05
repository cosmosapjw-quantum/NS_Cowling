// NS-URCA-01: GR radial modes of a cold HHJ-like npe-mu star.
// Units: nuclear MeV,fm; geometric km; eigenfrequency f in kHz (exp(+2 pi i f t)).
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using C=std::complex<double>;
constexpr double pi=3.14159265358979323846, hc=197.3269804, hb=6.582119569e-22, c=299792.458;
constexpr double conv=1.3238333135663825e-6, msun=1.4766250385, fq=2*pi*1000/c; // MeV/fm^3 -> km^-2; kHz -> km^-1
constexpr double n0=.16, nt=.08, mn=939., me=.51099895, mm=105.6583755, mpi=139.57039;
constexpr double E0=15.8,S0=32.,g2=1.29e-22,ga=1.26;
struct Lep{double n,pf,mu,e,p,k;};
Lep lepton(double mu,double m){
 if(mu<=m)return {0,0,m,0,0,0};
 double k=std::sqrt((mu-m)*(mu+m)),n=std::pow(k/hc,3)/(3*pi*pi),e;
 if(k/m<.12){double q=k/m,q2=q*q; e=n*m*(1+3*q2/10-3*q2*q2/56+q2*q2*q2/48-15*q2*q2*q2*q2/1408);}
 else e=(k*mu*(2*k*k+m*m)-std::pow(m,4)*std::asinh(k/m))/(8*pi*pi*hc*hc*hc);
 return {n,k,mu,e,n*mu-e,n*k*k/(3*mu)};
}
struct Matter{double n=0,e=0,p=0,kf=0,ke=0,xe=0,xm=0,h11=0,h22=0,h12=0,d1=0,d2=0,pn=0,pp=0,pe=0,pm=0,mue=0,mum=0;};
struct Eos{
 double soft,gam,A,kap,mu0,ht;Matter tr;std::vector<double> hs,ns,ps,es;
 Eos(double ss=.1,double gg=.7,int tab=12000):soft(ss),gam(gg){
  tr=core(nt); double gc=4./3.;kap=tr.p/std::pow(nt,gc);A=(tr.e-tr.p/(gc-1))/nt;mu0=A;ht=std::log((tr.e+tr.p)/(nt*mu0));
  if(!(A>0&&ht>0))throw std::runtime_error("bad crust match");
  for(int i=0;i<=tab;i++){double n=nt*std::exp(std::log(2./nt)*i/tab);auto t=core(n);double h=std::log((t.e+t.p)/(n*mu0));if(i&&h<=hs.back())throw std::runtime_error("non-monotone enthalpy");hs.push_back(h);ns.push_back(n);ps.push_back(t.p);es.push_back(t.e);}
 }
 Matter core(double n)const{
  double u=n/n0,s=soft,S=S0*std::pow(u,gam),den=1+s*u, f=E0*u*(u-2-s)/den;
  double fp=E0*((2*u-2-s)*den-s*u*(u-2-s))/(den*den),fpp=2*E0*(1+s)*(1+s)/(den*den*den);
  double lo=me,hi=4*S;for(int it=0;it<55;it++){double mu=(lo+hi)/2;double ne=lepton(mu,me).n,nm=lepton(mu,mm).n;if(mu+8*S*(ne+nm)/n>4*S)hi=mu;else lo=mu;}
  double mu=(lo+hi)/2;auto e=lepton(mu,me),m=lepton(mu,mm);Matter t;t.n=n;t.xe=e.n/n;t.xm=m.n/n;double xp=t.xe+t.xm,b=1-2*xp;
  t.e=n*(mn+f+S*b*b)+e.e+m.e;t.p=n*(u*fp+gam*S*b*b)+e.p+m.p;
  t.kf=n*(2*u*fp+u*u*fpp+gam*(1+gam)*S*b*b)+e.k+m.k;
  t.h11=8*S+e.pf*e.pf/(3*t.xe*mu);t.h12=8*S;t.h22=t.xm>0?8*S+m.pf*m.pf/(3*t.xm*mu):0;
  t.d1=4*gam*S*b-e.pf*e.pf/(3*mu);t.d2=4*gam*S*b-m.pf*m.pf/(3*mu);
  double dk=t.xm>0?n*(t.h22*t.d1*t.d1-2*t.h12*t.d1*t.d2+t.h11*t.d2*t.d2)/(t.h11*t.h22-t.h12*t.h12):n*t.d1*t.d1/t.h11;
  t.ke=t.kf-dk;t.pp=hc*std::cbrt(3*pi*pi*n*xp);t.pn=hc*std::cbrt(3*pi*pi*n*(1-xp));t.pe=e.pf;t.pm=m.pf;t.mue=mu;t.mum=mu;return t;
 }
 Matter crust(double h)const{Matter t;if(h<=0)return t;t.n=std::pow(mu0*std::expm1(h)/(4*kap),3);t.p=kap*std::pow(t.n,4./3.);t.e=A*t.n+3*t.p;t.kf=t.ke=4*t.p/3;return t;}
 double hc_at(double n)const{auto t=core(n);return std::log((t.e+t.p)/(n*mu0));}
 int idx(double h)const{auto it=std::upper_bound(hs.begin(),hs.end(),h);int i=int(it-hs.begin())-1;return std::clamp(i,0,int(hs.size())-2);}
 double frac(double h,int i)const{return (h-hs[i])/(hs[i+1]-hs[i]);}
 std::pair<double,double> pe_at(double h)const{if(h<ht){auto t=crust(h);return {t.p*conv,t.e*conv};}int i=idx(h);double f=frac(h,i);return {conv*(ps[i]+f*(ps[i+1]-ps[i])),conv*(es[i]+f*(es[i+1]-es[i]))};}
 Matter at(double h)const{if(h<ht)return crust(h);int i=idx(h);double f=frac(h,i);return core(ns[i]+f*(ns[i+1]-ns[i]));}
};
struct Node{double r,m,h;};
struct Star{std::vector<Node> v;double M,R,nuS,hc,nc;};
Star build(const Eos&e,double nc,int N){
 if(!(nc>nt&&nc<1.99&&N>=32))throw std::runtime_error("invalid central density/grid");
 Star st;st.nc=nc;st.hc=e.hc_at(nc);double xc=std::sqrt(st.hc-e.ht),xf=std::sqrt(st.hc), x=xc/(N*32.);auto ec=e.core(nc);double r=x/std::sqrt(2*pi*conv*(ec.e/3+ec.p)),m=4*pi/3*conv*ec.e*r*r*r;
 st.v.push_back({0,0,st.hc});st.v.push_back({r,m,st.hc-x*x});
 auto rhs=[&](double xx,double rr,double mm){auto [p,ep]=e.pe_at(std::max(0.,st.hc-xx*xx));double dr=2*xx*rr*(rr-2*mm)/(mm+4*pi*rr*rr*rr*p);return std::array<double,2>{dr,4*pi*rr*rr*ep*dr};};
 int ncore=std::max(16,int(std::round(N*xc/xf))),ncrust=std::max(12,N-ncore);
 auto step=[&](double target){double dt=target-x;auto a=rhs(x,r,m),b=rhs(x+dt/2,r+dt*a[0]/2,m+dt*a[1]/2),d=rhs(x+dt/2,r+dt*b[0]/2,m+dt*b[1]/2),f=rhs(target,r+dt*d[0],m+dt*d[1]);r+=dt*(a[0]+2*b[0]+2*d[0]+f[0])/6;m+=dt*(a[1]+2*b[1]+2*d[1]+f[1])/6;x=target;if(!std::isfinite(r)||r<=2*m)throw std::runtime_error("invalid TOV geometry");st.v.push_back({r,m,std::max(0.,st.hc-x*x)});};
 // Begin with geometrically increasing tiny steps to suppress central singular-RK startup error.
 double first=xc/ncore;while(2*x<first)step(2*x);step(first);std::vector<double> targets;for(int i=2;i<=ncore;i++)targets.push_back(xc*i/ncore);for(int i=1;i<=ncrust;i++)targets.push_back(xc+(xf-xc)*i/ncrust);
 // Explicitly split the mesh at cold muon and DU thresholds. The sharp DU step
 // is a model assumption; avoiding cross-threshold quadrature reduces grid alias.
 for(int k=0;k<3;k++){auto g=[&](double n){auto t=e.core(n);return k==0?t.mue-mm:k==1?t.pp+t.pe-t.pn:t.pp+t.pm-t.pn;};if(g(nt)<0&&g(nc)>0){double lo=nt,hi=nc;for(int i=0;i<55;i++){double mid=(lo+hi)/2;if(g(mid)>0)hi=mid;else lo=mid;}double xt=std::sqrt(std::max(0.,st.hc-e.hc_at((hi+lo)/2)));if(xt>x+1e-12&&xt<xc-1e-12)targets.push_back(xt);}}
 std::sort(targets.begin(),targets.end());for(double t:targets)if(t-x>1e-12)step(t);
 st.v.back().h=0;st.R=r;st.M=m;st.nuS=.5*std::log1p(-2*m/r);return st;
}
// degenerate direct Urca (Haensel et al. 2000 Eq.35); neutron-branch modified Urca (Harris 2024).
// Fixed effective masses are a declared sensitivity input, not obtained from the HHJ functional.
struct Rates{double e=0,m=0,du_e=0,du_m=0,mu_e=0,mu_m=0;};
Rates rates(const Matter&t,double T,double mr=0.8,double scale=1,double muscale=1,double width=0){
 Rates q;if(t.n<nt*.999||T<=0)return q;
 auto du=[&](double pf,double mu){if(pf<=0)return 0.;double margin=t.pp+pf-t.pn,gate=margin>0?1.:0.;
  // Diagnostic only: width>0 is a logistic smoothing in margin/T; width<0
  // deletes open phase space with margin <= |width| T. Neither is a finite-T rate.
  if(width>0)gate=1/(1+std::exp(-std::clamp(margin/(width*T),-700.,700.)));else if(width<0)gate=margin>-width*T?1.:0.;
  return gate*17/(240*pi)*g2*(1+3*ga*ga)*std::pow(mr*mn,2)*mu*std::pow(T,4);};
 auto mu=[&](double pf,double chem){if(pf<=0)return 0.;double theta=1;if(t.pp+pf>t.pn)theta=std::max(0.,1-3./8*std::pow(t.pp+pf-t.pn,2)/(t.pp*pf));return 367/(1152*pi*pi*pi)*g2*ga*ga*std::pow(mn/mpi,4)*std::pow(t.pn,4)*t.pp/std::pow(t.pn*t.pn+mpi*mpi,2)*std::pow(T,6)*theta*pf/chem;};
 double fac=scale/(t.n*hc*hc*hc*hb);q.du_e=fac*du(t.pe,t.mue);q.du_m=fac*du(t.pm,t.mum);q.mu_e=fac*mu(t.pe,t.mue);q.mu_m=fac*mu(t.pm,t.mum);q.e=q.du_e+q.mu_e;q.m=muscale*(q.du_m+q.mu_m);return q;
}
struct Spec{double r1=0,r2=0,w1=0,w2=0;}; // coordinate-time inverse km and stiffness MeV/fm3
Spec spec(const Matter&t,const Rates&q,double lapse){
 Spec z;double a=q.e*t.h11,b=q.m*t.h22,d=std::sqrt(q.e*q.m)*t.h12,x=std::sqrt(q.e)*t.d1,y=std::sqrt(q.m)*t.d2;
 if(a+b==0)return z;
 double theta=.5*std::atan2(2*d,a-b),co=std::cos(theta),si=std::sin(theta),l1=.5*(a+b+std::hypot(a-b,2*d));
 double l2=q.e*q.m*(t.h11*t.h22-t.h12*t.h12)/l1; if(q.e==0||q.m==0)l2=0;
 if(l1>0){z.r1=l1*lapse/c;z.w1=t.n*std::pow(co*x+si*y,2)/l1;}
 if(l2>0){z.r2=l2*lapse/c;z.w2=t.n*std::pow(-si*x+co*y,2)/l2;}
 return z;
}
struct Tri{std::vector<C>d,o,dp,op;explicit Tri(int n):d(n),o(n-1),dp(n),op(n-1){} };
struct Point{double w,kg,ke,kf,qq,ww,nu,r,h,n,p,e,xe,xm,h11,h22,h12,d1,d2;std::array<double,3> grad,mass;Matter t;};
struct Elem{std::array<Point,3> q;};
struct Model{Star st;std::vector<Elem> el;std::vector<double> md,mo;double T,ms,rs,mu_scale,width;std::vector<std::array<Spec,3>> spectra;
 Model(const Eos&e,Star ss,double tt,double mr,double scale,double mus,double wd=0):st(std::move(ss)),T(tt),ms(mr),rs(scale),mu_scale(mus),width(wd){
  int n=st.v.size();md.assign(n,0);mo.assign(n-1,0);el.resize(n-1);spectra.resize(n-1);
  const double xx[3]={-.7745966692414834,0,.7745966692414834},ww[3]={5./9,8./9,5./9};
  for(int i=0;i<n-1;i++){auto a=st.v[i],b=st.v[i+1];double dr=b.r-a.r;
   for(int j=0;j<3;j++){double f=(1+xx[j])/2,r=a.r+dr*f,h=a.h+f*(b.h-a.h),m=a.m+f*(b.m-a.m); // regular mass interpolation in r^3
    double den=b.r*b.r*b.r-a.r*a.r*a.r;if(den>0)m=a.m+(b.m-a.m)*(r*r*r-a.r*a.r*a.r)/den;
    Matter t=e.at(h);double p=t.p*conv,ep=t.e*conv,nu=st.nuS-h,la=-.5*std::log1p(-2*m/r),Pprime=-(ep+p)*(m+4*pi*r*r*r*p)/(r*(r-2*m));
    double fac=std::exp(la+3*nu)/(r*r),W=std::exp(3*la+nu)*(ep+p)/(r*r),Q=fac*(Pprime*Pprime/(ep+p)-4*Pprime/r-8*pi*std::exp(2*la)*p*(ep+p));
    double rr=r*r,r3=rr*r,z0=r3*(1-f),z1=r3*f,g0=3*rr*(1-f)-r3/dr,g1=3*rr*f+r3/dr,wt=dr*ww[j]/2;
    Point P{};P.w=wt;P.kg=fac*conv;P.ke=t.ke;P.kf=t.kf;P.qq=Q;P.ww=W;P.nu=nu;P.r=r;P.h=h;P.n=t.n;P.p=t.p;P.e=t.e;P.xe=t.xe;P.xm=t.xm;P.t=t;P.grad={wt*g0*g0,wt*g1*g1,wt*g0*g1};P.mass={wt*z0*z0,wt*z1*z1,wt*z0*z1};el[i].q[j]=P;
    spectra[i][j]=spec(t,rates(t,tt*std::exp(-nu),mr,scale,mus,wd),std::exp(nu));md[i]+=W*P.mass[0];md[i+1]+=W*P.mass[1];mo[i]+=W*P.mass[2];
   }
  }
 }
 std::pair<C,C> modulus(int i,int j,C f,int mode)const{auto &p=el[i].q[j];auto z=spectra[i][j];if(mode==0)return {p.ke,0.};if(mode==1)return {p.kf,0.};C s=C(0,fq)*f,K=p.kf,D=0.;for(auto [r,w]:{std::pair<double,double>{z.r1,z.w1},{z.r2,z.w2}})if(r>0){K-=w*r/(s+r);D+=w*r*C(0,fq)/((s+r)*(s+r));}return {K,D};}
 Tri matrix(C f,int mode)const{int n=st.v.size();Tri a(n);for(int i=0;i<n-1;i++)for(int j=0;j<3;j++){auto &p=el[i].q[j];auto [k,kp]=modulus(i,j,f,mode);C x=k*p.kg,y=kp*p.kg,omega2=f*f*fq*fq,od=2.*f*fq*fq;for(int k0=0;k0<3;k0++){C v=x*p.grad[k0]-(p.qq+omega2*p.ww)*p.mass[k0],d=y*p.grad[k0]-od*p.ww*p.mass[k0];if(k0==0){a.d[i]+=v;a.dp[i]+=d;}else if(k0==1){a.d[i+1]+=v;a.dp[i+1]+=d;}else{a.o[i]+=v;a.op[i]+=d;}}}return a;}
 int inertia(double f,int mode)const{auto a=matrix(f,mode);double d=a.d[0].real();int count=d<0;for(size_t i=1;i<a.d.size();i++){if(std::abs(d)<1e-200)d=std::copysign(1e-200,d);d=a.d[i].real()-std::norm(a.o[i-1])/d;count+=(d<0);}return count;}
 double realmode(int k,int mode)const{if(inertia(0,mode)>k)throw std::runtime_error("unstable real mode");double lo=0,hi=8;while(inertia(hi,mode)<=k){hi*=2;if(hi>100)throw std::runtime_error("cannot bracket mode");}for(int i=0;i<52;i++){double mid=(lo+hi)/2;if(inertia(mid,mode)>k)hi=mid;else lo=mid;}return (lo+hi)/2;}
 std::pair<C,std::vector<C>> ldlog(C f,int mode)const{auto a=matrix(f,mode);std::vector<C>d=a.d;C dp=a.dp[0],v=dp/d[0];for(size_t i=1;i<d.size();i++){C l=a.o[i-1]/d[i-1];d[i]-=l*a.o[i-1];dp=a.dp[i]-2.*l*a.op[i-1]+l*l*dp;v+=dp/d[i];}std::vector<C>y(d.size());y.back()=1;for(int i=int(d.size())-2;i>=0;i--)y[i]=-a.o[i]/d[i]*y[i+1];return {1./v,y};}
 struct Root{C f;std::vector<C> y;double resid,energy,fdamp;int it;};
 Root root(int k,int mode,C guess=0.)const{C f=guess;if(mode!=2)f=realmode(k,mode);else if(std::abs(f)==0)f=realmode(k,1);int it=0;double last=0;
  if(mode==2){for(;it<50;it++){auto d=ldlog(f,mode).first;if(!std::isfinite(std::abs(d)))throw std::runtime_error("nonfinite root iteration");if(std::abs(d)>.15*std::abs(f))d*=.15*std::abs(f)/std::abs(d);f-=d;last=std::abs(d);if(last<2e-11)break;}}if(it==50)throw std::runtime_error("root not converged");
  auto y=ldlog(f,mode).second;double norm=0;for(auto z:y)norm=std::max(norm,std::abs(z));for(auto&z:y)z/=norm;auto a=matrix(f,mode);double res=0,scale=0;for(size_t i=0;i<y.size();i++){C v=a.d[i]*y[i];double s=std::abs(v);if(i){C w=a.o[i-1]*y[i-1];v+=w;s+=std::abs(w);}if(i+1<y.size()){C w=a.o[i]*y[i+1];v+=w;s+=std::abs(w);}res=std::max(res,std::abs(v));scale=std::max(scale,s);}double mass=0,loss=0;for(size_t i=0;i<el.size();i++)for(int j=0;j<3;j++){auto p=el[i].q[j];double gg=p.grad[0]*std::norm(y[i])+p.grad[1]*std::norm(y[i+1])+2*p.grad[2]*std::real(std::conj(y[i])*y[i+1]),mm=p.mass[0]*std::norm(y[i])+p.mass[1]*std::norm(y[i+1])+2*p.mass[2]*std::real(std::conj(y[i])*y[i+1]);mass+=p.ww*mm;if(mode==2){auto z=spectra[i][j];C s=C(0,fq)*f;for(auto [r,w]:{std::pair<double,double>{z.r1,z.w1},{z.r2,z.w2}})if(r>0)loss+=p.kg*gg*w*r/std::norm(s+r);}}
  return {f,y,res/scale,mass,loss/(2*mass*fq),it};
 }
};
void header(std::ostream&o){o<<"ncentral,N,Tinf,mstar,rate_scale,mu_scale,width,mode,branch,M_sun,R_km,f_kHz,damp_Hz,tau_s,resid,energy_damp_Hz,it\n";}
void print(std::ostream&o,const Model&m,int N,int k,int b,const Model::Root&r){o<<std::setprecision(16)<<m.st.nc<<","<<N<<","<<m.T<<","<<m.ms<<","<<m.rs<<","<<m.mu_scale<<","<<m.width<<","<<k<<","<<b<<","<<m.st.M/msun<<","<<m.st.R<<","<<r.f.real()<<","<<1000*r.f.imag()<<","<<(r.f.imag()>0?1/(2*pi*1000*r.f.imag()):0)<<","<<r.resid<<","<<1000*r.fdamp<<","<<r.it<<"\n";}
int main(int argc,char**argv){try{
 std::string cmd=argc>1?argv[1]:"test";if(cmd=="test"){
  Eos e;double maxerr=0,mdk=0;for(int i=0;i<120;i++){double n=.081*std::pow(1.3/.081,i/119.),h=1e-5;auto t=e.core(n),a=e.core(n*std::exp(-h)),b=e.core(n*std::exp(h));maxerr=std::max(maxerr,std::abs((b.p-a.p)/(2*h)-t.ke)/std::max(1.,t.ke));auto q=rates(t,.8);auto z=spec(t,q,1.);mdk=std::max(mdk,std::abs(t.kf-t.ke-z.w1-z.w2)/std::max(1.,t.kf));if(t.ke<=0||t.kf<t.ke||t.kf>=t.e+t.p)throw std::runtime_error("EOS positivity/causality");}
  if(maxerr>3e-7||mdk>1e-10)throw std::runtime_error("derivative/spectral check");
  std::cout<<"EOS 120 points max derivative residual "<<maxerr<<" spectral residual "<<mdk<<"\n";
  auto st=build(e,.65,180);Model m(e,st,.7,.8,1,1);auto f=m.root(0,1),q=m.root(0,0),r=m.root(0,2);if(!(f.f.real()>q.f.real()&&r.f.imag()>0&&r.resid<1e-8&&std::abs(r.f.imag()-r.fdamp)<2e-8))throw std::runtime_error("mode check");header(std::cout);print(std::cout,m,180,0,0,q);print(std::cout,m,180,0,1,f);print(std::cout,m,180,0,2,r);return 0;}
 if(cmd=="sequence"){Eos e;int N=argc>2?std::stoi(argv[2]):240;std::cout<<"nc,M,R,du_e,du_mu,cs2_f,cs2_eq\n";for(int i=0;i<71;i++){double n=.16+i*(1.4-.16)/70;auto st=build(e,n,N);auto t=e.core(n);std::cout<<std::setprecision(14)<<n<<","<<st.M/msun<<","<<st.R<<","<<t.pp+t.pe-t.pn<<","<<t.pp+t.pm-t.pn<<","<<t.kf/(t.e+t.p)<<","<<t.ke/(t.e+t.p)<<"\n";}return 0;}
 if(cmd=="mass_nc") {if(argc!=5)throw std::runtime_error("mass_nc target soft gamma");double target=std::stod(argv[2]); Eos e(std::stod(argv[3]),std::stod(argv[4]));double lo=.16,hi=lo;for(int i=1;i<=100;i++){hi=.16+.012*i;if(build(e,hi,400).M/msun>=target)break;lo=hi;}if(lo>=hi)throw std::runtime_error("mass not bracketed");for(int i=0;i<42;i++){double mid=(lo+hi)/2;if(build(e,mid,400).M/msun>=target)hi=mid;else lo=mid;}std::cout<<std::setprecision(16)<<(lo+hi)/2<<"\n";return 0;}
 if(cmd=="run"){if(argc<6)throw std::runtime_error("run nc N Tinf prefix [mstar rate_scale mu_scale soft gamma width]");double nc=std::stod(argv[2]),T=std::stod(argv[4]),mr=argc>6?std::stod(argv[6]):.8,rs=argc>7?std::stod(argv[7]):1.,mus=argc>8?std::stod(argv[8]):1.,soft=argc>9?std::stod(argv[9]):.1,gam=argc>10?std::stod(argv[10]):.7,width=argc>11?std::stod(argv[11]):0.;int N=std::stoi(argv[3]);if(!(std::isfinite(T)&&std::isfinite(nc)&&std::isfinite(mr)&&std::isfinite(rs)&&std::isfinite(mus)&&std::isfinite(soft)&&std::isfinite(gam)&&std::isfinite(width)&&std::abs(width)<=10&&N<=8192&&T>=0&&T<=3&&mr>0&&mr<=1.5&&rs>=0&&mus>=0&&soft>0&&gam>0))throw std::runtime_error("invalid parameters");Eos e(soft,gam);Model m(e,build(e,nc,N),T,mr,rs,mus,width);header(std::cout);std::string pref=argv[5];std::ofstream prof(pref+"_profile.csv");prof<<"r,n,p,e,xe,xmu,nu,Kf,Ke,rate1,rate2,weight1,weight2,du_e,du_mu,muon_deg_ratio\n";for(size_t i=0;i<m.el.size();i++){auto p=m.el[i].q[1];auto q=m.spectra[i][1];auto t=p.t;prof<<std::setprecision(16)<<p.r<<","<<t.n<<","<<t.p<<","<<t.e<<","<<t.xe<<","<<t.xm<<","<<p.nu<<","<<p.kf<<","<<p.ke<<","<<q.r1*c<<","<<q.r2*c<<","<<q.w1<<","<<q.w2<<","<<t.pp+t.pe-t.pn<<","<<t.pp+t.pm-t.pn<<","<<(t.xm>0?T*std::exp(-p.nu)/(t.mum-mm):0)<<"\n";}
  std::ofstream qu(pref+"_quadrature.csv");qu<<"i,j,r,n,nu,Kf,Ke,H11,H12,H22,d1,d2,Me,Mmu,DUe,DUmu,MUe,MUmu,r1,r2,w1,w2,kg,Q,W,g0,g1,g01,m0,m1,m01\n";for(size_t i=0;i<m.el.size();i++)for(int j=0;j<3;j++){auto p=m.el[i].q[j];auto t=p.t;auto a=rates(t,T*std::exp(-p.nu),mr,rs,mus,width);auto z=m.spectra[i][j];qu<<std::setprecision(17)<<i<<","<<j<<","<<p.r<<","<<p.n<<","<<p.nu<<","<<p.kf<<","<<p.ke<<","<<t.h11<<","<<t.h12<<","<<t.h22<<","<<t.d1<<","<<t.d2<<","<<a.e<<","<<a.m<<","<<a.du_e<<","<<a.du_m<<","<<a.mu_e<<","<<a.mu_m<<","<<z.r1<<","<<z.r2<<","<<z.w1<<","<<z.w2<<","<<p.kg<<","<<p.qq<<","<<p.ww;for(double x:p.grad)qu<<","<<x;for(double x:p.mass)qu<<","<<x;qu<<"\n";}
  for(int k=0;k<2;k++){auto q=m.root(k,0),f=m.root(k,1),r=m.root(k,2,f.f);print(std::cout,m,N,k,0,q);print(std::cout,m,N,k,1,f);print(std::cout,m,N,k,2,r);std::ofstream y(pref+"_mode"+std::to_string(k)+".csv");y<<"r,xi_real,xi_imag,zeta_real,zeta_imag\n";for(size_t i=0;i<r.y.size();i++){auto a=m.st.v[i];C xi=a.r*std::exp(m.st.nuS-a.h)*r.y[i],z=a.r*a.r*a.r*r.y[i];y<<std::setprecision(16)<<a.r<<","<<xi.real()<<","<<xi.imag()<<","<<z.real()<<","<<z.imag()<<"\n";}}
  // export independent real generalized eigensystem inputs
  std::ofstream mat(pref+"_matrix.csv");mat<<"Ad_eq,Ao_eq,Ad_fr,Ao_fr,Md,Mo\n";auto q=m.matrix(0,0),f=m.matrix(0,1);for(size_t i=0;i<q.d.size();i++)mat<<std::setprecision(17)<<q.d[i].real()<<","<<(i<q.o.size()?q.o[i].real():0)<<","<<f.d[i].real()<<","<<(i<f.o.size()?f.o[i].real():0)<<","<<m.md[i]<<","<<(i<m.mo.size()?m.mo[i]:0)<<"\n";return 0;}
 throw std::runtime_error("unknown command");
 }catch(std::exception const&e){std::cerr<<"ERROR: "<<e.what()<<"\n";return 1;}}
