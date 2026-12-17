#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>
#include <cfloat>
#include <cfenv>
#if __has_include(<mpfr.h>)
#include <mpfr.h>
#endif
namespace upperquad {
#if !__has_include(<mpfr.h>)
extern "C" {
struct mpfr_data {long prec;int sign;long exponent;unsigned long* limbs;};
using mpfr_ptr=mpfr_data*;using mpfr_srcptr=const mpfr_data*;using mpfr_t=mpfr_data[1];
enum mpfr_rnd_t {MPFR_RNDN=0,MPFR_RNDZ=1,MPFR_RNDU=2,MPFR_RNDD=3};
void mpfr_init2(mpfr_ptr,long);
void mpfr_clear(mpfr_ptr);
int mpfr_set_d(mpfr_ptr,double,mpfr_rnd_t);
double mpfr_get_d(mpfr_srcptr,mpfr_rnd_t);
int mpfr_log(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_exp(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_erfc(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_sqrt(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_div(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_add(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_mul(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,mpfr_rnd_t);
}
#endif
#ifdef __FAST_MATH__
#error "No fast math"
#endif
static_assert(DBL_MANT_DIG==53 && FLT_EVAL_METHOD==0 && LDBL_MANT_DIG>=64);
inline void guard(bool b){if(!b){std::fprintf(stderr,"upperquad failed\n");std::abort();}}
struct I{
 double l,h;
 I(double a,double b):l(a),h(b){}
 double mid()const{return (l+h)*.5;}
};
#include "gl.hpp"
constexpr double pi=.314159265358979323846e1;
constexpr double logroot=.91893853320467274178;
constexpr double s0=.603777635988475,t0=.4010521641293752,v0=.9702941684202102;
constexpr double w0=1.0971347207006878,p0=.3035061238206401;
constexpr double l0=.25214336224089057,mu0=.040555454054657006;

struct Scalar{
 mpfr_t a,b,c,sq,one;
 Scalar(){
  for(auto p:{a,b,c,sq,one})mpfr_init2(p,128);
  mpfr_set_d(one,1,MPFR_RNDN);mpfr_set_d(sq,2,MPFR_RNDN);mpfr_sqrt(sq,sq,MPFR_RNDN);
 }
 ~Scalar(){for(auto p:{a,b,c,sq,one})mpfr_clear(p);}
 double expd(double x){mpfr_set_d(a,x,MPFR_RNDN);mpfr_exp(a,a,MPFR_RNDN);return mpfr_get_d(a,MPFR_RNDN);}
 double logd(double x){mpfr_set_d(a,x,MPFR_RNDN);mpfr_log(a,a,MPFR_RNDN);return mpfr_get_d(a,MPFR_RNDN);}
 void J(double x,double&j,double&lj){
  mpfr_set_d(a,-x,MPFR_RNDN);
  mpfr_div(a,a,sq,MPFR_RNDN);
  mpfr_erfc(a,a,MPFR_RNDN);
  mpfr_set_d(b,.5*x*x,MPFR_RNDN);mpfr_exp(b,b,MPFR_RNDN);
  mpfr_mul(a,a,b,MPFR_RNDN);
  mpfr_set_d(c,1.2533141373155002512,MPFR_RNDN);
  mpfr_mul(a,a,c,MPFR_RNDN);
  j=mpfr_get_d(a,MPFR_RNDN);
  mpfr_log(a,a,MPFR_RNDN);
  lj=mpfr_get_d(a,MPFR_RNDN);
 }
 void logistic(double x,double&f,double&g){
  mpfr_set_d(a,x,MPFR_RNDN);mpfr_exp(a,a,MPFR_RNDN);
  mpfr_add(b,a,one,MPFR_RNDN);
  mpfr_div(c,a,b,MPFR_RNDN);g=mpfr_get_d(c,MPFR_RNDN);
  mpfr_log(b,b,MPFR_RNDN);f=mpfr_get_d(b,MPFR_RNDN);
 }
};
struct Poly{
 double c[7];
 double operator()(double x)const{
   return c[0]+x*(c[1]+x*(c[2]+x*(c[3]+x*(c[4]+x*(c[5]+x*c[6])))));
 }
};
constexpr int Ntab=128;
inline std::vector<Poly> ljtab,sptab,sigtab;
inline void make_poly(std::vector<Poly>& table,const std::vector<double>& f){
 long double mat[7][7]={};
 for(int i=-3;i<=3;++i){
  auto p=mat[i+3];p[0]=1;int d=0,den=1;
  for(int j=-3;j<=3;++j)if(j!=i){
   ++d;den*=i-j;
   for(int k=d;k>=1;--k)p[k]=p[k-1]-j*p[k];
   p[0]*=-j;
  }
  for(int k=0;k<7;k++)p[k]/=den;
 }
 table.resize(f.size()-6);
 for(int i=0;i<int(table.size());i++)for(int j=0;j<7;j++){
  long double a=0;for(int k=0;k<7;k++)a+=f[i+k]*mat[k][j];
  table[i].c[j]=a;
 }
}
inline void tables(Scalar&m){
 std::vector<double> f,g;
 for(int i=-512*Ntab-3;i<=10*Ntab+3;i++){double t,a;m.J(i*1./Ntab,t,a);f.push_back(a);}
 make_poly(ljtab,f);f.clear();
 for(int i=-40*Ntab-3;i<=40*Ntab+3;i++){double a,b;m.logistic(i*1./Ntab,a,b);f.push_back(a);g.push_back(b);}
 make_poly(sptab,f);make_poly(sigtab,g);
}
inline double logJ(double x){
 if(x>=10.)return logroot+.5*x*x;
 int j=int(x*Ntab+512*Ntab+.5);double t=x*Ntab-(j-512*Ntab);
 return ljtab[j](t);
}
inline void soft(double x,double&l,double&p){
 if(x>40.){l=x;p=1;return;}
 if(x< -40.){l=p=0;return;}
 int j=int(x*Ntab+40*Ntab+.5);double t=x*Ntab-(j-40*Ntab);
 l=sptab[j](t);p=sigtab[j](t);
}
constexpr int count_h=19;
constexpr double heights[count_h]={.8,.65,.53,.43,.35,.28,.225,.18,.145,.115,.09,.07,.053,.04,.03,.022,.016,.011,.007};
struct FieldBox{
 double mmin=0,mmax=0,qmin=1e4,qmax=-1e4;
 double dm[2][count_h]={},dq[2][count_h]={};
 double mass,edge,tol;
};
struct One { double x,w,j,d; };
struct Rule{int n,sub;};
constexpr int nOrders=9;
constexpr int orders[nOrders]={8,12,16,20,24,32,40,48,64};
constexpr int nRules=15;
constexpr Rule rules[nRules]={{8,1},{12,1},{16,1},{20,1},{24,1},{32,1},{40,1},{48,1},{64,1},{48,2},{64,2},{48,4},{64,4},{64,8},{64,16}};
inline FieldBox boxes[18][18];
inline std::vector<One> xn[18][nRules],yn[18][nRules];
inline double rem[count_h][nRules];
inline double mulM=1/(s0*std::sqrt(l0)),mulQ=1/std::sqrt(mu0),tau=std::sqrt(mu0*(1+s0*s0));
inline void nodes(Scalar&m){
 for(int tile=0;tile<18;tile++){
 double center=tile-8.5;
 for(int i=0;i<nRules;i++){
  auto [n,d]=rules[i];
  for(int j=0;j<d;j++)for(auto gl:glrule(n)){
   double x=center-.5+.5*(2*j+1+gl.x.mid())/d;
   double wt=m.expd(-.5*x*x)*.19947114020071633897*gl.w.mid()/d;
   double jx,jy,lw,A=t0*x,B=v0-s0*x;
   m.J(A,jx,lw);m.J(B,jy,lw);
   xn[tile][i].push_back({x,wt,w0*jx,(1+A*jx)*w0*mulM});
   yn[tile][i].push_back({x,wt,jy,B});
  }
 }
 }
}
inline void setup_bounds(Scalar&m){
 for(int k=0;k<count_h;k++)for(int j=0;j<nRules;j++){
  auto [n,d]=rules[j]; double e=2*heights[k]*d;
  double r=(e+std::sqrt(1+e*e))*(1-1e-12),v=1.;
  for(int i=0;i<2*n-1;i++)v/=r;
  rem[k][j]=v*4.000001/(r-1);
 }
 for(int i=0;i<18;i++)for(int j=0;j<18;j++){
  auto &q=boxes[i][j];
  double hx=i-8.5,hz=j-8.5;
  double f=std::max(0.,std::abs(hx)-.95),g=std::max(0.,std::abs(hz)-.95);
  q.mass=.23*m.expd(-.5*(f*f+g*g));
  f=std::max(0.,std::abs(hx)-.5);g=std::max(0.,std::abs(hz)-.5);
  q.edge=.16*m.expd(-.5*(f*f+g*g));
  q.tol=.065*m.expd(-.19*(hx*hx+hz*hz));
  for(int u=-10;u<10;u++)for(int v=-10;v<10;v++){
    double a=t0*(hx+u*.1)-1e-8,A=a+.0401101;
    double b=v0-s0*(hz+(v+1)*.1)-1e-8,B=b+.0603801;
    double ja=logJ(a),jb=logJ(b),jA=logJ(A),jB=logJ(B);
    double ma=std::max(0.,a+m.expd(-ja)-.000001),mA=A+m.expd(-jA)+.000001;
    double mb=std::max(0.,b+m.expd(-jb)-.000001),mB=B+m.expd(-jB)+.000001;
    double p=std::max(0.,1/(1+m.expd(jB-ja)/w0)-1e-7);
    double P=std::min(1.,1/(1+m.expd(jb-jA)/w0)+1e-7);
    double z=(1-P)*mb-B,Z=(1-p)*mB-b,Zm=std::max(std::abs(z),std::abs(Z));
    q.mmin=(u==-10&&v==-10)?p*ma*mulM-.000001:std::min(q.mmin,p*ma*mulM-.000001);
    q.mmax=std::max(q.mmax,P*mA*mulM+.000001);
    q.qmin=std::min(q.qmin,z*mulQ-.000001);q.qmax=std::max(q.qmax,Z*mulQ+.000001);
    double h=std::min(.250001,P*(1-p)+1e-7);
    for(int dim=0;dim<2;dim++)for(int k=0;k<count_h;k++){
       double dy=heights[k]*(dim?.604:.402);
       double v0_=dim?mB:mA,p_=dim?(1-p):P;
       double low=std::sqrt(std::max(0.,1-h*std::min(4.,dy*dy*v0_*v0_)))-.5*p_*dy*dy;
       double dm,dq;
       if(low<.01)dm=dq=1e6;
       else{
        double cross=h*mA*mB;
        dm=dy*(dim?cross:P+h*mA*mA)/low*mulM;
        dq=dy*(dim?P+Zm*(1-p)*mB:cross)/low*mulQ;
       }
       q.dm[dim][k]=std::max(q.dm[dim][k],dm*1.00001+1e-10);
       q.dq[dim][k]=std::max(q.dq[dim][k],dq*1.00001+1e-10);
    }
    (void)ma;
  }
 }
}
inline void init(){
 guard(std::fegetround()==FE_TONEAREST);
 Scalar m; tables(m);nodes(m);setup_bounds(m);
}
struct result{double ll,lh,pl,ph;};
inline thread_local long long last_n=0;
inline result eval(double s,double w,double v,double lambda,double r,double tol=2e-5){
 guard(s>=-.72&&s<=.48&&w>=0&&w<=.89&&v>=.25&&v<=2.15&&lambda>=.0199&&lambda<=2.1&&std::abs(r)<=8.1);
 double d=1-w*w,e=std::sqrt(d),f=std::sqrt(lambda);
 double alpha=(tau+s)/f,beta=s/f,gamma=v/e,k=w/e,delta=-e*r;
 Scalar mpv;
 double lneta=.5*mpv.logd(p0/(d*lambda));
 double sl=0,sp=0,err=0; last_n=0;
 for(int i=0;i<18;i++)for(int j=0;j<18;j++){
   const auto &q=boxes[i][j];
   double x=i-8.5,z=j-8.5;
   double amin=gamma-k*(z+.95)+std::min(delta*q.qmin,delta*q.qmax)-1e-6;
   double amax=gamma-k*(z-.95)+std::max(delta*q.qmin,delta*q.qmax)+1e-6;
   double cmin=x*alpha-0.95*std::abs(alpha)+std::min(beta*q.mmin,beta*q.mmax)-1e-6;
   double cmax=x*alpha+0.95*std::abs(alpha)+std::max(beta*q.mmin,beta*q.mmax)+1e-6;
   double aa=std::max(std::abs(amin),std::abs(amax)),cc=std::max(std::abs(cmin),std::abs(cmax));
   double M=24+2*aa*aa+2*cc*cc;
   double budget=tol*q.tol;
   if(M*q.edge<=budget){err+=M*q.edge;continue;}
   int rule[2];double temp=0;
   for(int dim=0;dim<2;dim++){
     int h=0;
     for(;h<count_h;h++){
       if(q.dq[dim][h]>1e5||q.dm[dim][h]>1e5)continue;
       double da=std::abs(delta)*q.dq[dim][h]+(dim?k*heights[h]:0.)+1e-8;
       double dc=std::abs(beta)*q.dm[dim][h]+(dim?0.:std::abs(alpha)*heights[h])+1e-8;
       if(da>.94||dc>.94)continue;
       double oa=amax+da,oc=cmax+dc;
       double dA=std::max(.0,oa),dC=std::max(.0,oc);
       double scaleA=oa< -1?-1/oa:1+dA,scaleC=oc< -1?-1/oc:1+dC;
       if(da*scaleA+dc*scaleC<=1.8)break;
       double minA=amin-da,minC=cmin-dc;
       if(minA>0 && .5*minA*minA>2.3+lneta+.5*dC*dC)break;
       if(minC>0 && .5*minC*minC>2.3-lneta+.5*dA*dA)break;
     }
     if(h==count_h){temp=1e10;break;}
     double B=M*q.mass;
     int n=0;
     while(n+1<nRules && (n<8||heights[h]<=.45) && rem[h][n]*B>budget*.5)++n;
     temp+=rem[h][n]*B;
     rule[dim]=n;
   }
   if(temp>=M*q.edge){err+=M*q.edge;continue;}
   err+=temp;
   double local_l=0,local_p=0;
   auto &vx=xn[i][rule[0]],&vy=yn[j][rule[1]];
   last_n+=vx.size()*vy.size();
   for(auto X:vx){
     double rst=alpha*X.x,mod=beta*X.d, rowl=0,rowp=0;
     for(auto Y:vy){
       double inv=1/(X.j+Y.j);
       double av=gamma-k*Y.x+delta*mulQ*(1-Y.d*X.j)*inv;
       double cv=rst+mod*inv;
       double la=logJ(av),lc=logJ(cv),kl,pk;
       soft(lneta+lc-la,kl,pk);
       rowl+=Y.w*(kl+la-.5*av*av-logroot);
       rowp+=Y.w*pk;
     }
     local_l+=X.w*rowl;local_p+=X.w*rowp;
   }
   sl+=local_l;sp+=local_p;
 }
 double ea=std::abs(delta)*1.0e-9+3e-12,ec=std::abs(beta)*6.0e-10+2.5e-11/f+3e-12;
 double A=std::abs(gamma)+1.1*k+15*std::abs(delta);
 double C=1.1*std::abs(alpha)+6*std::abs(beta);
 double round=2e-9+ea*(1+2*A)+ec*(1+C)+1e-11*(1+A*A+C*C);
 err=1.00001*err+round;
 return {sl-err,sl+err,std::max(0.,sp-err),std::min(1.,sp+err)};
}
}
