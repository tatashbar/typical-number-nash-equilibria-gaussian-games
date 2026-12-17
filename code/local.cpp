// Rigorous local Hessian check (Lemma 10, Section 7.4 of the paper).
// g++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off -fopenmp local.cpp -l:libmpfr.so.6 -o local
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
#define check(ok) do { if(!(ok)){ std::fprintf(stderr,"FAIL at line %d\n",__LINE__);std::abort();}} while(0)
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
#include "gl.hpp"
#include <array>
#include <algorithm>
I bin(double x){return {x,x};}
I pm(double a){return {-a,a};}
double mag(I a){return std::max(-a.l,a.h);}
void print(const char *s,I x){printf("%s [%.11g, %.11g]\n",s,x.l,x.h);}
const int N=4;
using V=std::array<I,N>;
using Hess=std::array<V,N>;
using Cube=std::array<Hess,N>;
struct Jet {
 I v; V g{}; Hess h{}; Cube t{};
 Jet()=default;
 Jet(I x):v(x){}
 Jet(int x):v(I(x)){}
 Jet(I x,int i):v(x){g[i]=1;}
};
Jet operator+(const Jet& a,const Jet& b){
 Jet c(a.v+b.v); for(int i=0;i<N;i++){
  c.g[i]=a.g[i]+b.g[i];
  for(int j=0;j<=i;j++){
   c.h[i][j]=a.h[i][j]+b.h[i][j];
   for(int k=0;k<=j;k++)c.t[i][j][k]=a.t[i][j][k]+b.t[i][j][k];
  }
 }return c;
}
Jet operator-(const Jet& a,const Jet& b){
 Jet c(a.v-b.v); for(int i=0;i<N;i++){
  c.g[i]=a.g[i]-b.g[i];
  for(int j=0;j<=i;j++){
   c.h[i][j]=a.h[i][j]-b.h[i][j];
   for(int k=0;k<=j;k++)c.t[i][j][k]=a.t[i][j][k]-b.t[i][j][k];
  }
 }return c;
}
Jet operator*(I a,const Jet& b){
 Jet c(a*b.v); for(int i=0;i<N;i++){
  c.g[i]=a*b.g[i];
  for(int j=0;j<=i;j++){
   c.h[i][j]=a*b.h[i][j];
   for(int k=0;k<=j;k++)c.t[i][j][k]=a*b.t[i][j][k];
  }
 }return c;
}
I cross(const Jet& a,const Jet& b,int i,int j,int k){
 return a.h[i][j]*b.g[k]+a.h[i][k]*b.g[j]+a.h[j][k]*b.g[i];
}
Jet operator*(const Jet& a,const Jet& b){
 Jet c(a.v*b.v);for(int i=0;i<N;i++){
  c.g[i]=a.v*b.g[i]+b.v*a.g[i];
  for(int j=0;j<=i;j++){
   c.h[i][j]=a.v*b.h[i][j]+b.v*a.h[i][j]+a.g[i]*b.g[j]+a.g[j]*b.g[i];
   for(int k=0;k<=j;k++)c.t[i][j][k]=a.v*b.t[i][j][k]+b.v*a.t[i][j][k]+cross(a,b,i,j,k)+cross(b,a,i,j,k);
  }
 }return c;
}
Jet comp(const Jet& x,I v,I g,I h,I t){
 Jet a(v);for(int i=0;i<N;i++){
  a.g[i]=x.g[i]*g;
  for(int j=0;j<=i;j++){
   a.h[i][j]=x.h[i][j]*g+x.g[i]*x.g[j]*h;
   for(int k=0;k<=j;k++)a.t[i][j][k]=x.t[i][j][k]*g+cross(x,x,i,j,k)*h+x.g[i]*x.g[j]*x.g[k]*t;
  }
 }return a;
}
Jet invrt(const Jet& x){I v=1/rt(x.v);return comp(x,v,-v/(2*x.v),3*v/(4*sq(x.v)),-15*v/(8*sq(x.v)*x.v));}
Jet logj(const Jet& x){return comp(x,ln(x.v),1/x.v,-1/sq(x.v),2/(sq(x.v)*x.v));}
const int DEG=12;
struct Jtab{
 static constexpr int R=16*256;
 std::vector<std::array<I,DEG+1>> table;
 Jtab(){
  for(int i=-R;i<=R;++i){
   I c=bin(i/256.);
   std::array<I,DEG+1> a;
   a[0]=norm*ex(sq(c)/2)*Phi(c);
   a[1]=1+c*a[0];
   for(int j=2;j<=DEG;j++)a[j]=(a[j-2]+c*a[j-1])/j;
   table.push_back(a);
  }
 }
 I J(double x)const{
  int i=(int)std::round(x*256);
  check(std::abs(i)<=R);
  auto &a=table[i+R];
  I z=bin(x)-bin(i/256.); check(mag(z)<.002);
  I t=a[DEG];
  for(int j=DEG-1;j>=0;--j)t=t*z+a[j];
  return t+pm(a[0].h*1e-16);
 }
} table;
struct Site {
 I J,m,var,third;
 Site(I x){
  I x0=bin(x.l),x1=bin(x.h);
  I J0=table.J(x.l),J1=table.J(x.h);
  J=I(J0.l,J1.h);
  I u=x0+1/J0,v=x1+1/J1;
  m=I(u.l,v.h);
  var=I(std::max(0.,(1-u/J0).l),std::min(1.,(1-v/J1).h));
  third=(sq(m)-var)/J;
  third.l=std::max(0.,third.l);
  check(third.l<=third.h);
 }
};
I prob(I ratio){
 return 1/(1+1/ratio);
}
const I pst=bin(.3035061238)+pm(1.e-9);
const I q1=bin(5.2049209083)+pm(2.e-9);
const I q0=bin(1.3905273741)+pm(1.e-9);
const I origlambda=bin(.0661031328)+pm(1.e-10);
const I origmu=bin(.0106322155)+pm(1.e-10);
const I orignu=bin(1.8950303507)+pm(2.e-10);
const I B=rt(q0/q1),T=rt(origmu*q1),D=1-sq(B),A=D*T,nu=orignu/rt(q1),lam=origlambda*q1;
const I w0=rt(pst/(lam*D));
struct Node{
 I g,wt; Site f;
 Node(I x,I w,bool first):g(x),wt(w),f(first? x*T/rt(lam):(nu-B*x)/rt(D)){}
};
std::vector<Node> nodes(int panels,int rule,bool first){
 std::vector<Node> res;I step=Q(11,panels);
 for(int j=0;j<panels;j++)for(auto v:glrule(rule)){
  I x=-11+step*(2*j+1+v.x); res.emplace_back(x,step*v.w*phi(x),first);
 }return res;
}
const double dl[]={.98095937,-.04303935,.11294804,-.26443644};
const double dr[]={.28955848,.74083061,-2.81498894,-.52359535};
struct Sums{
 I avg;
 V grad{};
 Hess hp{},hl{};Cube tp{},tl{};
 void add(const Sums& b){
  avg=avg+b.avg;
  for(int i=0;i<N;i++){
   grad[i]=grad[i]+b.grad[i];
   for(int j=0;j<=i;j++){hp[i][j]=hp[i][j]+b.hp[i][j];hl[i][j]=hl[i][j]+b.hl[i][j];
    for(int k=0;k<=j;k++){tp[i][j][k]=tp[i][j][k]+b.tp[i][j][k];tl[i][j][k]=tl[i][j][k]+b.tl[i][j][k];}
   }
  }
 }
};
Hess run(double radius,int panels,int rule){
 I r=pm(radius);
 Jet s(r,0),w(B+r,1),y(A+r,2),v(nu+r,3);
 Jet l(lam),R(0);
 for(int k=0;k<N;k++){
  l.g[k]=bin(dl[k])+pm(1e-12);R.g[k]=bin(dr[k])+pm(1e-12);
  l.v=l.v+l.g[k]*r;R.v=R.v+R.g[k]*r;
 }
 auto d=1-w*w, Y=y+d*R,Dc=w+y-Jet(B+A);
 auto L=invrt(l),V=invrt(d),f=invrt(l*d);
 auto det=Q(1,2)*l-(B+A)*s-s*s-T*y-Q(1,4)*Dc*Dc+Q(1,2)*(Y*V)*(Y*V);
 auto ah=(Jet(T)+s)*L,am=s*L;
 auto b0=v*V,bz=w*V,bq=d*R*V;
 auto chi=Q(-1,2)*logj(l*d);
 I expchi=rt(pst)*f.v;
 auto hh=nodes(panels,rule,true),zz=nodes(panels,rule,false);
 std::vector<Sums> res(hh.size());
 I DD=rt(D),scM=1/(rt(lam)*B),scQ=1/(rt(D)*T);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<(int)hh.size();i++){
   const Node& u=hh[i]; Sums& out=res[i];
   for(const Node& t:zz){
    I wt=u.wt*t.wt;
    I pbase=prob(w0*u.f.J/t.f.J);
    I M=scM*(pbase*u.f.m),Q0=scQ*((1-pbase)*t.f.m-(nu-B*t.g)/DD);
    auto x=u.g*ah+M*am, z=b0-t.g*bz-Q0*bq;
    Site X(x.v),Z(z.v);
    I p=prob(expchi*X.J/Z.J),q=1-p,pq=p*q;
    auto y1=chi+comp(x,0,X.m,X.var,X.third);
    auto y2=comp(z,0,Z.m,Z.var,Z.third);
    auto diff=y1-y2;
    out.avg=out.avg+wt*p;
    for(int k=0;k<N;k++){
      out.grad[k]=out.grad[k]+wt*pq*diff.g[k];
      for(int j=0;j<=k;j++){
       I outer=diff.g[k]*diff.g[j];
       out.hp[k][j]=out.hp[k][j]+wt*pq*(diff.h[k][j]+(q-p)*outer);
       I Hl=p*y1.h[k][j]+(q*Z.m-z.v)*z.h[k][j]+(q*Z.var-1)*z.g[k]*z.g[j]+pq*outer;
       out.hl[k][j]=out.hl[k][j]+wt*Hl;
       if(radius>0)for(int m=0;m<=j;m++){
        I cr=cross(diff,diff,k,j,m),cb=cross(z,z,k,j,m);
        I outer3=outer*diff.g[m];
        I T_p=pq*(diff.t[k][j][m]+(q-p)*cr+(1-6*pq)*outer3);
        I T_l=p*y1.t[k][j][m]+(q*Z.m-z.v)*z.t[k][j][m]+(q*Z.var-1)*cb+q*Z.third*z.g[k]*z.g[j]*z.g[m]+pq*(cr+(q-p)*outer3);
        out.tp[k][j][m]=out.tp[k][j][m]+wt*T_p;
        out.tl[k][j][m]=out.tl[k][j][m]+wt*T_l;
       }
      }
    }
   }
 }
 Sums all;for(auto &a:res)all.add(a);

 I err=pm(.00001);
 all.avg=all.avg+err;
 for(int i=0;i<N;i++){
  all.grad[i]=all.grad[i]+err;
  for(int j=0;j<=i;j++)all.hp[i][j]=all.hp[i][j]+err;
 }
 Hess h{};Cube third{};
 for(int i=0;i<N;i++)for(int j=0;j<=i;j++){
   h[i][j]=det.h[i][j]+all.hl[i][j]+err+((all.avg-pst)*all.hp[i][j]+all.grad[i]*all.grad[j])/pst;
   h[j][i]=h[i][j];
   for(int k=0;k<=j;k++){
    I a=det.t[i][j][k]+all.tl[i][j][k]+err+((all.avg-pst)*(all.tp[i][j][k]+err)+all.hp[i][j]*all.grad[k]+all.hp[i][k]*all.grad[j]+all.hp[j][k]*all.grad[i])/pst;
    third[i][j][k]=third[i][k][j]=third[j][i][k]=third[j][k][i]=third[k][i][j]=third[k][j][i]=a;
   }
 }
 printf("rad %.9g\n",radius);
 if(radius==0)return h;
 Hess rem{};
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
   for(int k=0;k<N;k++)rem[i][j]=rem[i][j]+r*third[i][j][k];
 }
 return rem;
}
void test(Hess h){
 for(auto &r:h){for(I a:r)printf("[%.6f,%.6f] ",a.l,a.h);puts("");}
 double maxpivot=-10;
 for(int s=0;s<8;s++){
  Hess m{};
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    m[i][j]=bin((((s>>i)^(s>>j))&1)?h[i][j].l:h[i][j].h);
  }
  for(int i=0;i<N;i++){
    maxpivot=std::max(maxpivot,m[i][i].h);
    check(m[i][i].h<0);
    for(int j=i+1;j<N;j++)for(int k=i+1;k<N;k++)m[j][k]=m[j][k]+m[j][i]*m[i][k]/(-m[i][i]);
  }
 }
 printf("max pivot %.9g\n",maxpivot);
 puts("PASS");
}
int main(){ check(std::fegetround()==FE_TONEAREST);
 std::setbuf(stdout,nullptr);
 print("B",B);print("A",A);print("T",T);print("nu",nu);print("lam",lam);
 int panels=46,rule=64;
 auto h=run(0,panels,rule);test(h);
 {
  auto e=run(.005000001,panels,rule);
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)e[i][j]=e[i][j]+h[i][j];
  test(e);
 }
}
