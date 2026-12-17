// run_all.sh defines VERIFY. A build without this flag is for exploration only.
#ifdef VERIFY
#include "upperquad.hpp"
#endif

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <map>
#include <set>
#include <limits>
#include "field.hpp"
using namespace std;
using P=array<double,4>;
struct Sol{double f,l,r;};
const double B=.5168716405306949,A=.1723972427251446,T=.2352442151414171,nu=.8306328501171909,p=.30350612382,l0=.34406157801485154,Z=B+A,ro=.756;
const double target=.13862455786;
double sq(double a){return a*a;}
struct Objective{
 double val,a,b,aa,ab,bb;
};
double J(double x){
 if(x < -24){double t=1/(x*x);return -1/x*(1-t*(1-3*t*(1-5*t*(1-7*t*(1-9*t)))));}
 return 1.2533141373155003*exp(.5*x*x)*erfc(-.7071067811865475*x);
}
Objective eval(double s,double w,double y,double v,double l,double r){
 const double D=1-w*w, e=sqrt(D),k=sqrt(l),h0=sqrt(p)/e/k;
 double V=0,P0=0,F=0,G=0,FF=0,FG=0,GG=0,K=0,L=0,KK=0,KL=0,LL=0;
 for(auto a: ::sample){
  if(a.wt<1e-14)continue;
  double x=(T*a.h+s*(a.M+a.h))/k, z=(v-w*a.z)/e-r*e*a.Q,g=-e*a.Q;
  if(max(x,z)>35)return {1e6,0,0,0,0,0};
  double j=J(x),d=J(z),n=h0*j+d,b=h0*j/n,c=d/n,m=x+1/j,m2=1+x*m,m4=3*m2+x*(2*m+x*m2), N=z+1/d;
  double f=-.5*m2/l, ff=.25*(m4-m2*m2)/(l*l),r1=g*N,r2=g*g*(1+z*N-N*N);
  double wt=a.wt, bc=b*c*wt;
  V+=wt*(log(n)-.9189385332046727-.5*z*z); P0+=wt*b;
  F+=wt*b*f; G+=wt*(c*r1-g*z);
  FF+=wt*b*ff+bc*f*f; GG+=wt*(c*r2-g*g)+bc*r1*r1; FG-=bc*f*r1;
  K+=bc*f; L-=bc*r1;
  KK+=bc*(ff+(c-b)*f*f); KL-=bc*(c-b)*f*r1; LL+=bc*((c-b)*r1*r1-r2);
 }
 double d=clamp(P0/sqrt(p),.5,sqrt(.38)),g=d/sqrt(p)-1,c=(d==.5||d==sqrt(.38))?0:1/p;
 return {.5*l-s*Z-s*s-T*y-.25*sq(w+y-Z)+.5*sq(y/e+e*r)+V-p*.5+.5*(sq(P0/sqrt(p)-sqrt(p))-sq(P0/sqrt(p)-d)),
 .5+F+g*K,y+D*r+G+g*L,FF+g*KK+c*K*K,FG+g*KL+c*K*L,D+GG+g*LL+c*L*L};
}
P coord(P x){
 double m=1/sqrt(1+x[1]*x[1]);
 return {x[0],x[1]*m,(x[2]+ro*x[1])*m,x[3]*m};
}
Sol solve(P x){
 auto [s,w,y,v]=coord(x);
 double l=clamp(l0+.98095937*s-.04303935*(w-B)+.11294804*(y-A)-.26443644*(v-nu),.09,1.3), r=clamp(.28955848*s+.74083061*(w-B)-2.81498894*(y-A)-.52359535*(v-nu),-6.,6.);
 Objective o=eval(s,w,y,v,l,r);
 for(int it=0;it<9;it++){
  double det=o.aa*o.bb-o.ab*o.ab;
  if(det<=1e-9)break;
  double dl=(o.bb*o.a-o.ab*o.b)/det,dr=(o.aa*o.b-o.ab*o.a)/det;
  if(abs(dl)+abs(dr)<1e-6)break;
  bool success=false;
  for(double f=1;f>.003;f*=.5){
   double a=clamp(l-f*dl,max(.04,.45*l),2.),b=clamp(r-f*dr,-7.95,7.95);
   Objective t=eval(s,w,y,v,a,b);
   if(t.val<o.val){o=t;l=a;r=b;success=true;break;}
  }
  if(!success)break;
 }
 // Reduce the dual when the remote minimum has ample slack.
 double best=min(0.04,o.val+.15);
 if(abs(r)>.55){
  for(double q=.5;q<abs(r);q+=.25){
   double u=copysign(q,r);
   Objective a=eval(s,w,y,v,l,u);
   if(a.val<best||q>=2.){o=a;r=u;break;}
  }
 }
 return {o.val,l,r};
}
double dist(P x){
 auto [s,w,y,v]=coord(x);return max({abs(s),abs(w-B),abs(y-A),abs(v-nu)});
}

// Proposals above are ordinary floating point. Only interval-checked
// inequalities below can close a box. Coordinates x = s, W, X, V.
namespace proof {
struct I{ double l,h;
 I(double a=0):l(a),h(a){}
 I(double a,double b):l(a),h(b){if(!isfinite(a)||!isfinite(b)||a>b)abort();}
 double width()const{return h-l;}
 double mid()const{return (h+l)*.5;}
};
double up(double a){return nextafter(a,INFINITY);}
double dn(double a){return nextafter(a,-INFINITY);}
I operator+(I x,I y){return I(dn(x.l+y.l),up(x.h+y.h));}
I operator-(I x){return I(-x.h,-x.l);}
I operator-(I x,I y){return x+(-y);}
I operator*(I x,I y){
 double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
 return I(dn(min({a,b,c,d})),up(max({a,b,c,d})));
}
I inv(I x){if(!(x.l>0))abort();return {dn(1/x.h),up(1/x.l)};}
I root(I x){if(x.l<0)abort();return {dn(sqrt(x.l)),up(sqrt(x.h))};}
I operator/(I x,I y){return x*inv(y);}
I sqr(I x){return I(x.l<=0&&x.h>=0?0:dn(min(x.l*x.l,x.h*x.h)),up(max(x.l*x.l,x.h*x.h)));}
double mag(I x){return max(abs(x.l),abs(x.h));}
I pad(double x,double r){return I(x)+I(-r,r);}
// Enclosures at the certified root, using D=1 before normalization.
const I sr=pad(.603777635988475,5.01e-13), pr=pad(.30350612382064,7.e-13);
const I qn=1+sqr(sr),Br=sr/root(qn),Tr=root(qn*pad(.040555454054657,2.3e-13));
const I Ar=Tr/qn,Zr=Br+Ar,nur=pad(.97029416842021,5.1e-13)/root(qn);
const I rr=Br*qn*pad(.25214336224089,7.5e-13)/Tr;
const I gam=ro; // exact binary64
const I amax=root(I(38)/100);
const double target0=.13862455786;
double radius=.0005;
struct Box{P lo,hi;};
struct Test{
 P point;
 Sol opt;
 I R;
 double estimate,bound=1000000,tol;
 bool checked=false;
 Test(P x):point(x){
  opt=solve(x);R=opt.r/root(1+sqr(x[1])); 
  double gap=max(1e-10,target0-opt.f);
  tol=clamp(gap*.007,1.e-10,.00015);
  estimate=opt.f+tol*2+clamp(1.e-6*pow(20*dist(x),2),2.e-10,.0003);
 }
 void evaluate(){
  if(checked)return;
  auto [s,W,f,V]=point;
  I c=root(1+sqr(W)),w=I(W)/c,y=(f+gam*W)/c,v=I(V)/c,D=1-sqr(w);
  double l=opt.l,r=opt.r;
  if(!(l>=.0399&&l<=2.001&&abs(r)<8 && w.h<.9 && v.h<2.2 && D.l>.2))abort();
#ifdef VERIFY
  auto res=upperquad::eval(s,w.mid(),v.mid(),l,r,tol);
  // Coordinate conversion at a vertex changes integral bounds by at
  // most the following term. See text for the Lipschitz bound.
  I err=I(20000)*(I(mag(w-w.mid()))+I(mag(v-v.mid())));
  I pl=I(res.pl,res.ph)+I(-err.h,err.h);
  I val=I(res.ll,res.lh)+I(-err.h,err.h);
  I u=pl/root(pr),D1=sqr(u-root(pr));
  double sep=max({0.,dn(.5-u.h),dn(u.l-amax.h)});
  I obj=I(l)/2-s*Zr-sqr(s)-Tr*y-sqr(w+y-Zr)/4+sqr(y+D*r)/(2*D)
        +val-pr/2+(D1-sqr(sep))/2;
  bound=obj.h;
#else
  bound=estimate;
#endif
  checked=true;
 }
};
map<P,Test> memo;
int deep,leaves,emptycount,localcount,fail,rounds,verified;
double worst=-1e9;
struct Leaves{Box b;int dep;};
vector<Leaves> waiting;
set<Test*> pending;
P vertex(Box b,int i){P a;for(int j=0;j<4;j++)a[j]=(i>>j)&1?b.hi[j]:b.lo[j];return a;}
I axis(Box b,int i){return {b.lo[i],b.hi[i]};}
double certified_max(double a,double b,double cost){
 double m=max(a,b),d=dn(m-min(a,b));
 if(cost<=0||d>=cost)return m;
 return (m+sqr(I(cost)-d)/(4*I(cost))).h;
}
double worstFail=-1e99;
void branch(Box b,int dep){
 deep=max(deep,dep);
 const I s=axis(b,0),W=axis(b,1),X=axis(b,2),V=axis(b,3);
 I sw=sqr(W),D=inv(root(1+sw)),w((I(W.l)/root(1+sqr(W.l))).l,(I(W.h)/root(1+sqr(W.h))).h);
 I y=(X+gam*W)*D,v=V*D;
 if(v.h<.629999||v.l>.980001||y.h<-.710001||y.l>.710001||w.l>.880001||s.l>.460001||s.h<-.710001){emptycount++;return;}
 if(max({mag(s),mag(w-Br),mag(y-Ar),mag(v-nur)})<radius){localcount++;return;}
 array<Test*,16> a; bool ready=true;
 for(int i=0;i<16;i++){
   P x=vertex(b,i);auto p=memo.try_emplace(x,x);
   a[i]=&p.first->second;
   if(!a[i]->checked)ready=false;
 }
 double dr=0,dw=0;
 for(int i=0;i<16;i++){
  if(!(i&4))dr=max(dr,(a[i]->R-a[i|4]->R).h);
  if(!(i&2))dw=max(dw,mag(a[i]->R-a[i|2]->R));
 }
 I D3=D*D*D,D5=D3*D*D;
 I P0=(X+(1+gam)*W)*D,P1=(1+gam-X*W)*D3;
 I y2=((2*sw-1)*X-3*gam*W)*D5,P2=((2*sw-1)*X-3*(1+gam)*W)*D5;
 I G2=sqr(gam)-1-Tr*y2-(sqr(P1)+(P0-Zr)*P2)/2;
 double nc=max(0.,((sw-1)*sqr(sqr(D))).h);
 I h0=I(s.h)-s.l,h1=I(W.h)-W.l,h2=I(X.h)-X.l,h3=I(V.h)-V.l;
 // cost means the coefficient of the interpolation residual t*(1-t).
 P c={sqr(h0).h, ((nc-G2)*sqr(h1)/2+mag(gam-rr)*h1*dw).h,
      (h2*dr-(1-sqr(D)/2)*sqr(h2)/2).h, (sqr(h3)/2).h};
 double vtx[16];
 for(int i=0;i<16;i++)vtx[i]=a[i]->checked?a[i]->bound:a[i]->estimate;
 for(int j:{2,1,0,3})for(int i=0;i<16;i++)if(!(i>>j&1))
   vtx[i]=certified_max(vtx[i],vtx[i|(1<<j)],c[j]);
 if(vtx[0]<target0){
   if(!ready){for(auto t:a)if(!t->checked)pending.insert(t);waiting.push_back({b,dep});return;}
   leaves++; worst=max(worst,vtx[0]);return;
 }
 int idx=0;
 c[1]=max(c[1],.04*sq(h1.h));c[2]=max(c[2],.04*sq(h2.h));
 for(int j=1;j<4;j++)if(c[j]>c[idx])idx=j;
 if(fail>0)return;
 if(dep>=77||c[idx]<1e-14||memo.size()>260000){
   if(fail++<4||vtx[0]>worstFail+1e-5)printf("unresolved %.12g cost %.4g at %.7g %.7g %.7g %.7g (depth %d)\n",vtx[0],c[idx],b.lo[0],b.lo[1],b.lo[2],b.lo[3],dep);
   worstFail=max(worstFail,vtx[0]);return;
 }
 Box x=b,ybox=b;
 double mid=.5*(b.hi[idx]+b.lo[idx]);
 if(I(mid).l<=b.lo[idx]||I(mid).h>=b.hi[idx])abort();
 x.hi[idx]=ybox.lo[idx]=mid;
 branch(x,dep+1);branch(ybox,dep+1);
}
int run(){
 setbuf(stdout,0);
#ifdef VERIFY
 upperquad::init();
#endif
 Box b={{-.71875,0.,-2.90625,.625},{.46875,1.859375,.71875,2.078125}};
 printf("checking cover, local radius %.10g, rho [%.14f, %.14f]\n",radius,rr.l,rr.h);
 branch(b,0);
 while(waiting.size() && !fail){
  vector<Test*> t(pending.begin(),pending.end());pending.clear();
  sort(t.begin(),t.end(),[](Test* x,Test* y){return x->point<y->point;});
  vector<Leaves> old;old.swap(waiting);
  printf("round %d: %zu boxes, %zu new calls\n",++rounds,old.size(),t.size());
  verified+=t.size();int count=0;
  #pragma omp parallel for schedule(dynamic,3)
  for(int i=0;i<(int)t.size();i++){
   t[i]->evaluate();
   #pragma omp atomic update
   count++;
   if(i%1000==0)printf("  vertex group at %d\n",i);
  }
  for(auto const& q:old)branch(q.b,q.dep);
 }
 printf("vertices %d, depth %d, accepted %d, exterior %d, local %d, unresolved %d, largest upper %.15g\n",verified,deep,leaves,emptycount,localcount,fail,worst);
 if(fail||!(worst<target0))return 1;
#ifdef VERIFY
 puts("PASS: global inequality outside local box.");
#else
 puts("Exploration only.");
#endif
 return 0;
}
}
int main(int argc,char**argv){
 proof::radius=.0049999;
 return proof::run();
}
