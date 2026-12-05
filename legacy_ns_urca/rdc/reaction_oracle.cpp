// Independent direct-coordinate reaction response at specified thermodynamic data.
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
using C=std::complex<double>;
int main(){
 const double n=.798214,nu=-.907589,H11=1684.667681,H12=788.568854,H22=1769.370292,d1=95.298210,d2=109.615627,M1=15.108961,M2=15.106067;
 const double Kf=857.833730,c=299792.458,pi=std::acos(-1.);
 const double lam1=M1*H11,lam2=M2*H22,disc=std::hypot(lam1-lam2,2*std::sqrt(M1*M2)*H12);
 const double e1=(lam1+lam2+disc)/2,e2=M1*M2*(H11*H22-H12*H12)/e1;
 const double theta=.5*std::atan2(2*std::sqrt(M1*M2)*H12,lam1-lam2),v1=std::sqrt(M1)*d1,v2=std::sqrt(M2)*d2;
 const double w1=n*std::pow(std::cos(theta)*v1+std::sin(theta)*v2,2)/e1,w2=n*std::pow(-std::sin(theta)*v1+std::cos(theta)*v2,2)/e2;
 std::cout<<std::setprecision(16)<<"f_kHz,K_real,K_imag,work_resid,spectral_resid\n";
 for(double f:{.01,.1,1.,1.729757,6.229003,100.}){
  double om=2*pi*1000*f*std::exp(-nu);C s(0,om),a=s+M1*H11,b=M1*H12,cc=M2*H12,d=s+M2*H22,det=a*d-b*cc;
  C x=(d*M1*d1-b*M2*d2)/det,y=(a*M2*d2-cc*M1*d1)/det,K=Kf-n*(d1*x+d2*y),q1=H11*x+H12*y-d1,q2=H12*x+H22*y-d2;
  double wr=std::abs(K.imag()-n*(M1*std::norm(q1)+M2*std::norm(q2))/om);
  C Ks=Kf-w1*e1/(s+e1)-w2*e2/(s+e2);
  std::cout<<f<<","<<K.real()<<","<<K.imag()<<","<<wr<<","<<std::abs(K-Ks)<<"\n";
  if(wr>1e-9||std::abs(K-Ks)>1e-9||K.imag()<0)return 1;
 }
 std::cout<<"rates_km_inverse,"<<e1*std::exp(nu)/c<<","<<e2*std::exp(nu)/c<<"\n";
}
