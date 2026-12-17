// Scalar root, stability factor and value (Lemma 4, Section 4.2 of the paper). No external data.
// g++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off rs_root.cpp -l:libmpfr.so.6 -o rs_root
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>
#include <map>
#include <utility>
#include <cfloat>
#include <cfenv>
#if __has_include(<mpfr.h>)
#include <mpfr.h>
#else
// Minimal declarations for the stock 64-bit Linux MPFR 4 ABI if only the
// shared runtime is installed. Prefer the official header when available.
static_assert(sizeof(long)==8 && sizeof(void*)==8);
extern "C" {
struct mpfr_data { long prec; int sign; long exponent; unsigned long *limbs; };
using mpfr_ptr=mpfr_data*;
using mpfr_srcptr=const mpfr_data*;
using mpfr_t=mpfr_data[1];
enum mpfr_rnd_t {MPFR_RNDN=0,MPFR_RNDZ=1,MPFR_RNDU=2,MPFR_RNDD=3};
void mpfr_init2(mpfr_ptr,long);
void mpfr_clear(mpfr_ptr);
int mpfr_set_d(mpfr_ptr,double,mpfr_rnd_t);
double mpfr_get_d(mpfr_srcptr,mpfr_rnd_t);
int mpfr_log(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_exp(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_erfc(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_sqrt(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_const_pi(mpfr_ptr,mpfr_rnd_t);
const char *mpfr_get_version();
}
#endif
#ifdef __FAST_MATH__
#error "Do not use fast math."
#endif
static_assert(std::numeric_limits<double>::is_iec559 && DBL_MANT_DIG==53 && FLT_EVAL_METHOD==0);
void check(bool ok){if(!ok){std::fputs("FAILED\n",stderr);std::abort();}}
double down(double x){return std::nextafter(x,-INFINITY);}
double up(double x){return std::nextafter(x,INFINITY);}
struct I{
 double l,h;
 I():l(0),h(0){}
 I(int i):l(i),h(i){}
 I(double a,double b):l(a),h(b){check(std::isfinite(a)&&std::isfinite(b)&&a<=b);}
};
I operator+(I a,I b){return {down(a.l+b.l),up(a.h+b.h)};}
I operator-(I a){return {-a.h,-a.l};}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
 double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,w=a.h*b.h;
 return {down(std::min({x,y,z,w})),up(std::max({x,y,z,w}))};
}
I operator/(I a,I b){check(b.l>0);return a*I(down(1/b.h),up(1/b.l));}
I sq(I a){return a*a;}
I Q(int a,int b){return I(a)/b;}
struct MP {
 mpfr_t x;
 MP(){mpfr_init2(x,96);}
 ~MP(){mpfr_clear(x);}
 double get(double v,mpfr_rnd_t r,int(*fn)(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t)){
  check(mpfr_set_d(x,v,MPFR_RNDN)==0); fn(x,x,r);return mpfr_get_d(x,r);
 }
 I pi(){
  mpfr_const_pi(x,MPFR_RNDD);double lo=mpfr_get_d(x,MPFR_RNDD);
  mpfr_const_pi(x,MPFR_RNDU);return {lo,mpfr_get_d(x,MPFR_RNDU)};
 }
} mp;
I ex(I x){return {mp.get(x.l,MPFR_RNDD,mpfr_exp),mp.get(x.h,MPFR_RNDU,mpfr_exp)};}
I ln(I x){check(x.l>0);return {mp.get(x.l,MPFR_RNDD,mpfr_log),mp.get(x.h,MPFR_RNDU,mpfr_log)};}
I rt(I x){check(x.l>0);return {mp.get(x.l,MPFR_RNDD,mpfr_sqrt),mp.get(x.h,MPFR_RNDU,mpfr_sqrt)};}
const I pi=mp.pi(),root2=rt(2),norm=rt(2*pi),r0=pi/2,b=rt(2/pi);
I Phi(I x){I a=-x/root2;return I(mp.get(a.h,MPFR_RNDD,mpfr_erfc),mp.get(a.l,MPFR_RNDU,mpfr_erfc))/2;}
I phi(I x){return ex(-sq(x)/2)/norm;}
// Site stationarity, existence, and stability. See the accompanying proof.
#include "gl.hpp"
#include <array>
I exact(double a){return I(a,a);}
I pm(double a){return I(-a,a);}
double mag(I a){return std::max(-a.l,a.h);}
void print(const char*label,I x){std::printf("%s [%.16g, %.16g]\n",label,x.l,x.h);}
constexpr int L=25;
using Pack=std::array<I,L>;
struct Node {I f,u,x,w;};
std::vector<Node> grid(int nPanels,I alpha,I shift){
 std::vector<Node> nodes;
 I r=Q(12,nPanels);
 for(int j=0;j<nPanels;j++){
  I mid=-12+(2*j+1)*r;
  for(auto g: glrule(64)){
    I x=mid+r*g.x;
    I u=alpha*x+shift;
    I f=norm*ex(sq(u)/2)*Phi(u);
    nodes.push_back({f,u,x,r*g.w*phi(x)});
  }
 }
 return nodes;
}
void add(Pack& p,const Pack& q,int count){for(int i=0;i<count;++i)p[i]=p[i]+q[i];}
// A binary tree, contiguous leaves, power of two leaf count.
struct Sums{
 Pack sums[13];
 Sums():sums{}{}
 void include(int j,Pack a,int count){
   int k=0;
   while(j&1){add(a,sums[k],count);j>>=1;++k;}
   sums[k]=a;
 }
};
Pack integrate(I s,I t,I nu,bool full){
 auto xs=grid(16,t,0);
 auto ys=grid(32,s,nu);
 check(xs.size()==1024 && ys.size()==2048);
 I w=rt(1+sq(s)-sq(t));
 const int cnt=full?25:5;
 Sums outer;
 for(int i=0;i<1024;++i){
  Node xx=xs[i];
  I a=xx.u,Fx=w*xx.f,F1x=w+a*Fx;
  Sums inner;
  for(int j=0;j<2048;++j){
   Node yy=ys[j];
   I b=yy.u,Fy=yy.f,F1y=1+b*Fy;
   I K=Fx+Fy,den=1/K;
   I p=Fx*den,C=Fy*den,m=F1x*den,c=F1y*den,r=c-b;
   Pack res={p,m,c,sq(m),sq(r)};
   if(full){
    I Vx=p+a*m-sq(m),Vy=C+b*c-sq(c),A=-m*c;
    res[5]=sq(Vx);res[6]=sq(1-Vy);res[7]=sq(A);res[8]=ln(K);
    // First derivatives of p, c, m^2, (c-b)^2 with respect to
    // log w, t and b, integrating b-derivatives with multipliers z,1.
    I wP=p*C, xP=m*C, yP=-p*c;
    I wm=m*C, wc=yP;
    I dm=2*m,dr=2*r;
    // Pack row [log w, t, s (nu derivative times z), nu]
    res[9]=wP;res[10]=xx.x*xP;res[11]=yy.x*yP;res[12]=yP;
    res[13]=wc;res[14]=xx.x*A;res[15]=yy.x*Vy;res[16]=Vy;
    res[17]=dm*wm;res[18]=dm*(xx.x*Vx);res[19]=dm*(yy.x*A);res[20]=dm*A;
    res[21]=dr*wc;res[22]=dr*(xx.x*A);res[23]=dr*(yy.x*(Vy-1));res[24]=dr*(Vy-1);
   }
   I wt=xx.w*yy.w;
   for(int k=0;k<cnt;++k)res[k]=res[k]*wt;
   inner.include(j,res,cnt);
  }
  outer.include(i,inner.sums[11],cnt);
 }
 Pack result=outer.sums[10];
 for(int k=0;k<cnt;++k)result[k]=result[k]+pm(1e-14);
 return result;
}
using V=std::array<I,3>;
using Mat=std::array<V,3>;
int main(){
 std::setbuf(stdout,nullptr);
 check(std::fegetround()==FE_TONEAREST);
 std::printf("MPFR %s / directed endpoints, GL64 x GL64, 16 x 32 panels\n",mpfr_get_version());
 // The center, radius and inverse preconditioner are exact binary numbers.
 I s0=exact(0.603777635988475), t0=exact(0.4010521641293752),v0=exact(0.9702941684202102);
 I radius=exact(5e-13),ds=pm(radius.l);
 Mat B={{{exact(-7.22242),exact(-1.92326),exact(1.54378)},
         {exact(-5.60324),exact(-6.68673),exact(2.20595)},
         {exact(-4.15508),exact(-1.50880),exact(-2.99976)}}};
 Pack base=integrate(s0,t0,v0,false);
 I lam0=base[0]/(1+sq(s0)-sq(t0));
 V f={base[3]-lam0*sq(s0),base[4]-lam0*sq(t0),base[2]-v0};
 for(I u:f)print("F(center)",u);
 I s=s0+ds,t=t0+ds,v=v0+ds;
 check(s.l>.60 && s.h<.61 && t.l>.4 && t.h<.41 && v.l>.96 && v.h<.98);
 I w2=1+sq(s)-sq(t),w=rt(w2);
 Pack q=integrate(s,t,v,true);
 I p=q[0],lam=p/w2,mu=lam*sq(t);
 Mat J{};
 for(int j=0;j<3;++j){
   I dlogw=j==0?s/w2:(j==1?-t/w2:I(0));
   auto deriv=[&](int a){return dlogw*q[a]+q[a+(j==0?2:(j==1?1:3))];};
   I dlam=deriv(9)/w2-2*lam*dlogw;
   J[0][j]=deriv(17)-dlam*sq(s)-(j==0?2*s*lam:I(0));
   J[1][j]=deriv(21)-dlam*sq(t)-(j==1?2*t*lam:I(0));
   J[2][j]=deriv(13)-(j==2?1:0);
 }
 for(int i=0;i<3;i++){
   I err=0,row=0;
   for(int j=0;j<3;j++){
    I g=(i==j);
    for(int k=0;k<3;k++)g=g-B[i][k]*J[k][j];
    row=row+exact(mag(g));
    err=err+B[i][j]*f[j];
   }
   print("preconditioned residual",err);print("row norm upper",row);
   check(row.h<down(2e-6) && mag(err)<down(4e-13) && (exact(mag(err))+row*radius).h<radius.l);
 }
 // lambda,muscaled relative to D=1. Convert to strategy mass one.
 I m=q[1],D=lam/sq(m),q0=D*sq(s),q1=D+q0,nu=v*rt(D);
 I origlam=sq(m),origmu=origlam*sq(t);
 I at=(q[7]+rt(q[5]*q[6]))/lam;
 I rate=2*q[8]-sq(v)-sq(s)-ln(2*pi);
 print("s",s);print("t",t);print("v",v);print("w",w);
 print("p",p); print("lambda_D1",lam); print("mu_D1",mu);
 print("mean a",m);print("D",D);print("q0",q0);print("q1",q1);
 print("lambda",origlam);print("mu",origmu);print("nu",nu);print("phi",ln(p)/2);
 print("AT",at);print("RS functional",rate);
 auto narrow=[](I v,double x){check(mag(v-exact(x))<1e-7);};
 narrow(p,.3035061238);narrow(D,3.8143935342);narrow(q0,1.3905273741);narrow(q1,5.2049209083);
 narrow(origlam,.0661031328);narrow(origmu,.0106322155);narrow(nu,1.8950303507);
 narrow(rate,.27724911583);check(at.l>up(.5757946787) && at.h<down(.5757946793));
 check(rate.l>up(.27724911574) && rate.h<down(.27724911592));
 check(origlam.l>up(.06610313276) && origlam.h<down(.06610313279));
 check(origmu.l>up(.01063221549) && origmu.h<down(.01063221551));
 check(nu.l>up(1.8950303505) && nu.h<down(1.8950303510));
 check(mag(q1-exact(5.2049209083))<down(1.9e-9));
 check(mag(q0-exact(1.3905273741))<down(.9e-9));
 check(mag(nu-exact(1.8950303507))<down(1.9e-10));
 check(mag(s-s0)<down(5.01e-13) && mag(t-t0)<down(5.01e-13) && mag(v-v0)<down(5.01e-13));
 check(mag(w-exact(1.0971347207006878))<down(4.7e-13));
 check(mag(p-exact(.30350612382064))<down(7e-13));
 check(mag(lam-exact(.25214336224089))<down(7.5e-13));
 check(mag(mu-exact(.040555454054657))<down(2.3e-13));
 std::puts("PASS: local scalar root, stability, value");
}
