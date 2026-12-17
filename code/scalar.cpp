// Scalar pair bound (Theorem 5, Sections 4.3 and 4.4 of the paper). Needs gl.hpp validated by gauss_check.py.
// g++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off scalar.cpp -l:libmpfr.so.6 -o scalar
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
#include <cassert>
const I eps0=Q(1,10000000);
I plusminus(I a){return {-a.h,a.h};}
I field(int center){return Q(center,100000000)+plusminus(eps0);}
const I ss=field(60377764),tt=field(40105216),vv=field(97029417),ww=field(109713472);
const I err=Q(5,1000000);
I fixed(double u){return {u,u};}
I absmax(I a){return fixed(std::max(std::abs(a.l),std::abs(a.h)));}
I pos(I a){return {std::max(0.,a.l),std::max(0.,a.h)};}
I hull(I a,I b){return {a.l,b.h};}
I range(I a){return I(std::max(0.,a.l),std::min(1.,a.h));}
I max0(I a){return a.h>0?fixed(a.h):0;}
struct Axis{
    I density, c, F, K, H;
    Axis(I x,bool first):density(phi(x)),c(first?tt*x:vv-ss*x),F(Phi(c)),K(F/phi(c)),H(c+1/K){}
};
struct Field{
    I p,q,h,m,c,F;
    Field(const Axis& X,const Axis& Y,bool first):p(range(1/(1+(first?1/ww:ww)*(Y.K/X.K)))),q(range(1/(1+(first?ww:1/ww)*(X.K/Y.K)))),h(pos(p*X.H)),m(h-X.c),c(X.c),F(X.F){}
};
// Bound each analytic integrand for complexification of one Gaussian input.
void envelope(){
    const I delta=Q(23,100);
    check((ss*Q(3,8)).h<delta.l && (tt*Q(3,8)).h<delta.l);
    std::vector<Axis> members[2];
    for(int j=-100;j<100;++j)for(int k:{0,1})members[k].emplace_back(hull(Q(j,16),Q(j+1,16)),k==0);
    double envmax=0, vmax=0;
    for(auto &U:members[0])for(auto &V:members[1]){
        Field X(U,V,true),Y(V,U,false);
        I w=U.density*V.density*ex(Q(9,128));
        auto var=[](const Field& F,const Axis& A){return 1+F.p*F.q*sq(A.H);};
        I v=fixed(std::max(var(X,U).h,var(Y,V).h));
        vmax=std::max(vmax,v.h);
        I amp=1/(1-sq(delta)*v/2);
        I e=delta*v*amp;
        check(amp.h<2);
        for(auto &f:{X,Y}){
            I H=absmax(f.h)+e, M=absmax(f.m)+e;
            I a=delta+e,d=delta+a;
            I dF=f.F*(1-sq(delta)/2); 
            I boundA=4*ex(sq(H));
            I boundB=8*ex(sq(H)+sq(e+a)+sq(d))/sq(dF);
            I hh=pos(-f.c);
            I expC=f.c.h < -e.h/2?sq(H)-2*sq(hh):2*sq(M);
            I boundC=4*ex(expC+2*sq(d))/sq(sq(dF));
            I mx=w*(boundA+boundB+boundC+16+16*sq(H));
            envmax=std::max(envmax,mx.h);
        }
    }
    std::printf("Envelope var <= %.8g and integrands <= %.8g\n",vmax,envmax);
    I glerr=Q(8*144,1)*fixed(envmax)/fixed(549755813888.); // 8*144*M/2^39
    check(glerr.h<err.l);
}
// Entire function tables. Arguments at nodes and interpolation residuals
// evaluated by interval arithmetic. Uniform step 1/64.
const int SHIFT=640, WIDTH=22*64, DGR=9;
const I rem=plusminus(fixed(0x1p-57)); // 3*(1/64)^10/(1-1/64)
struct Taylor{
    I f[DGR+1]={0,0,0,0,0,0,0,0,0,0};
    I at(I delta)const{
        check(delta.l>=-0.015625 && delta.h<=0.015625);
        I t=f[DGR];
        for(int i=DGR-1;i>=0;--i)t=t*delta+f[i];
        return t+rem;
    }
};
const I step=fixed(1./64.);
int near(I x){return int(std::round((x.l+x.h)*32));}
I base(int i){return fixed(i/64.);}
struct Exponential{
    Taylor polynomial;
    std::vector<I> table;
    Exponential(){
        polynomial.f[0]=1;
        for(int i=1;i<=DGR;++i)polynomial.f[i]=polynomial.f[i-1]/i;
        for(int i=-4096;i<=4096;++i)table.push_back(ex(base(i)));
    }
    I val(I x)const{
        int n=near(x);check(n>=-4096&&n<=4096);
        return table[n+4096]*polynomial.at(x-base(n));
    }
} fast;
struct Gaussian{
    std::vector<Taylor> density,cdf;
    I val(I x)const{
        int n=near(x); check(n>=-SHIFT&&n<=WIDTH-SHIFT);
        return range(cdf[n+SHIFT].at(x-base(n)));
    }
    Gaussian(I slope){
        for(int n=-SHIFT;n<=WIDTH-SHIFT;++n){
            I x=base(n);
            Taylor P,F;
            P.f[0]=phi(x*slope);F.f[0]=Phi(x*slope);
            for(int j=1;j<=DGR;++j){
                P.f[j]=-sq(slope)*(x*P.f[j-1]+(j>1?P.f[j-2]:I(0)))/j;
                F.f[j]=slope*P.f[j-1]/j;
            }
            density.push_back(P);cdf.push_back(F);
        }
    }
} normal(1);
struct Bivariate{
    std::vector<Taylor> cdf;
    I val(I x)const{
        int n=near(x);check(n>=-SHIFT&&n<=WIDTH-SHIFT);
        return range(cdf[n+SHIFT].at(x-base(n)));
    }
    Bivariate(const Gaussian& small){
        I last(0,Phi(-10).h);
        for(int j=0;j<=WIDTH;++j){
            Taylor poly;
            poly.f[0]=last;
            for(int k=1;k<=DGR;++k){
                I total=0;
                for(int l=0;l<k;++l)total=total+normal.density[j].f[l]*small.cdf[j].f[k-1-l];
                poly.f[k]=total*2/k;
            }
            last=range(poly.at(step));
            cdf.push_back(poly);
        }
    }
};
struct Values{
    I A=0,B=0,C=0;
    void add(I a,I b,I c){A=A+a;B=B+b;C=C+c;}
    void correct(){A=A+plusminus(err);B=B+plusminus(err);C=C+plusminus(err);}
    I at(I theta)const{return A*sq(theta)+B*theta+C;}
};
struct Node{
    I a,b,c,h,m,F,z;
    Node(Field f,I w):a(w*sq(f.q)),b(2*w*f.p*f.q),c(w*sq(f.p)),h(f.h),m(f.m),F(f.F),z(f.c){}
};
struct List{
    std::vector<Node> nodes;
    Values zero{};
    I meanq=0,z=0;
    void push(Field f,I w){
        nodes.emplace_back(f,w);
        const auto &v=nodes.back();
        zero.add(v.a,v.b,v.c);
        meanq=meanq+w*f.q;
        z=z+v.a*sq(f.h);
    }
    void correct(){zero.correct();meanq=meanq+plusminus(err);z=z+plusminus(err);}
} lists[2];
void prepare(){
    std::vector<Axis> axes[2];
    for(int i=-6;i<6;++i)for(auto u:glrule(20)){
        I x=i+(1+u.x)/2;
        for(int j:{0,1}){
            Axis a(x,j==0);
            a.density=a.density*u.w/2;
            axes[j].push_back(a);
        }
    }
    for(auto &x:axes[0])for(auto &y:axes[1]){
        I w=x.density*y.density;
        lists[0].push(Field(x,y,true),w);lists[1].push(Field(y,x,false),w);
    }
    for(auto &list:lists)list.correct();
}
Values evaluate(I r,const List& list,const Gaussian& gp,const Bivariate& g2,bool endpoint=false){
    Values data;
    I twoR=2*r;
    I rr=twoR/(1+r);
    for(auto &node:list.nodes){
        I h=node.h,m=node.m;
        I u=node.z-r*m;
        I A=fast.val(rr*sq(h));
        I B=endpoint?fast.val(sq(h))/sq(node.F):fast.val(sq(h)-sq(h-r*m))*sq(gp.val(u)/node.F);
        I C=fast.val(twoR*sq(m))*sq((endpoint?normal.val(u):g2.val(u))/sq(node.F));
        data.add(node.a*A,node.b*B,node.c*C);
    }
    data.correct();
    return data;
}
const int mesh[]={250000,390000,540000,680000,780000,850000,900000,930000,950000,967000,977000,985000,990000,993000,995250,996800,997850,998550,999000,999320,999540,999690,999790,999860,999905,999936,999957,999971,999980,999986,999990,999993,999995};
I scalarR(int r){return Q(r,1000000);}
I theta(I r){return rt(1-sq(r));}
I small(I r,Values V,const List &list){
    I z=list.z;
    I factor=2*r*z-list.zero.B/2;check(factor.h<0);
    auto rest=[&](I u){return (V.at(u)-list.zero.at(u)-2*r*z*sq(1-u))/sq(r);};
    I a=rest(1),b=rest(theta(r));
    return fixed(std::max(a.h,b.h))-list.meanq;
}
const I mass=sq(1-2*Phi(-6));
double between(I a,I b,Values prev,Values next){
    double worst=-1;
    // Subdivide only to verify a scalar polynomial interpolation inequality.
    constexpr int n=8192;
    for(int j=0;j<n;++j){
        I t=I(double(j)/n,double(j+1)/n),r=a+t*(b-a),u=theta(r);
        I A=prev.at(u),B=next.at(u);
        I result=(A+t*(B-A)-mass)/sq(r);
        worst=std::max(worst,result.h);
    }
    return worst;
}
int main(){
    std::setbuf(stdout,nullptr);
    check(std::fegetround()==FE_TONEAREST);
    std::printf("MPFR %s; all interval checks enabled\n",mpfr_get_version());
    envelope();prepare();
    Values prev[2]{};I prevR=0;
    double maxbound[2]={-1,-1};
    for(int n:mesh){
        I r=scalarR(n);
        Gaussian gp(rt((1-r)/(1+r))); Bivariate g2(gp);
        std::printf("r=%.6f",r.l);
        for(int j:{0,1}){
            Values V=evaluate(r,lists[j],gp,g2);
            V.A=V.A/(1-sq(r));
            I finalBound=V.at(theta(r));
            double upper=prevR.l==0?small(r,V,lists[j]).h:between(prevR,r,prev[j],V);
            std::printf(" side%d T<=%.8f ratio<=%.8f",j,finalBound.h,upper);
            maxbound[j]=std::max(maxbound[j],upper);
            prev[j]=V;
        }
        prevR=r;
        std::printf("\n");
    }
    Bivariate zero(normal);
    for(int j:{0,1}){
        Values V=evaluate(1,lists[j],normal,zero,true);
        I upper=V.A+V.C+theta(prevR)*V.B-mass;
        std::printf("Endpoint side%d A<=%.8f C<=%.8f B*<=%.8f ratio<=%.8f\n",j,V.A.h,V.C.h,V.B.h,upper.h);
        maxbound[j]=std::max(maxbound[j],upper.h);
    }
    std::printf("Global including all interpolation errors, before tails: %.8f, %.8f\n",maxbound[0],maxbound[1]);
    check(maxbound[0]<-Q(5,1000).h && maxbound[1]<-Q(5,1000).h);
    std::puts("PASS");
}
