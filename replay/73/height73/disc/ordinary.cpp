#include <fstream>
std::ofstream dump("ordinary_M.log");
// Independent ordinary jets, with identical geometric chain to jets.cpp.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
constexpr int q=293,p=73,N=q+1,g=193,basis=228,num=p*p/2;
int mod(int v){return (v%q+q)%q;}
int red(int v){return (v%p+p)%p;}
int invq[q];
#include <gmpxx.h>
#include <cstdlib>
using Nat=mpz_class;
constexpr int d=37,stride=2*d-1;
Nat Q;
struct F{
    array<int,d> v{};
    F(int a=0){v[0]=mod(a);}
    bool operator==(const F& a)const{return v==a.v;}
    bool operator!=(const F& a)const{return v!=a.v;}
    F inverse()const;
};
F operator+(const F& a,const F& b){F c;for(int i=0;i<d;++i)c.v[i]=mod(a.v[i]+b.v[i]);return c;}
F operator-(const F& a,const F& b){F c;for(int i=0;i<d;++i)c.v[i]=mod(a.v[i]-b.v[i]);return c;}
F operator-(const F& a){return F()-a;}
F operator*(const F& a,const F& b){
    int z[stride]={};
    for(int i=0;i<d;++i)for(int j=0;j<d;++j)z[i+j]+=a.v[i]*b.v[j];
    for(int i=d;i<stride;++i){z[i-d]-=58*z[i];z[i-d+1]-=z[i];}
    F c;
    for(int i=0;i<d;++i)c.v[i]=mod(z[i]);
    return c;
}
F power(F a,Nat e){
    F b=1;
    for(;e>0;e/=2){if(e%2!=0)b=b*a;a=a*a;}
    return b;
}
F F::inverse()const{
    assert(*this!=0);
    F b=power(*this,Q-2);
    assert((*this)*b==1);
    return b;
}
F operator/(const F& a,const F& b){return a*b.inverse();}
ostream& operator<<(ostream& os,F v){for(int x:v.v)os<<x<<",";return os;}
F frob(F a){return power(a,q);}
static_assert(N*d*292*292<(1<<30));
int n=1;
struct R {
    array<F,N> a;
    R(F x=0){a[0]=x;}
    F& operator[](int j){return a[j];}
    F operator[](int j)const{return a[j];}
    bool operator==(const R& b)const{return equal(a.begin(),a.begin()+n,b.a.begin());}
};
R operator+(const R& a,const R& b){ R r;for(int i=0;i<n;++i)r[i]=a[i]+b[i];return r;}
R operator-(const R& a,const R& b){ R r;for(int i=0;i<n;++i)r[i]=a[i]-b[i];return r;}
R operator*(F a,const R& b){ R r;for(int i=0;i<n;++i)r[i]=a*b[i];return r;}
R operator*(const R& a,const R& b){
    uint32_t r[N*stride]={},s[N*stride]={};
    for(int i=0;i<n;++i){
        copy_n(a.a[i].v.data(),d,r+i*stride);
        copy_n(b.a[i].v.data(),d,s+i*stride);
    }
    Nat x,y,z;
    mpz_import(x.get_mpz_t(),n*stride,-1,sizeof(uint32_t),0,0,r);
    mpz_import(y.get_mpz_t(),n*stride,-1,sizeof(uint32_t),0,0,s);
    z=x*y;
    mpz_fdiv_r_2exp(z.get_mpz_t(),z.get_mpz_t(),32UL*n*stride);
    fill_n(r,n*stride,0);
    mpz_export(r,nullptr,-1,sizeof(uint32_t),0,0,z.get_mpz_t());
    R c;
    for(int i=0;i<n;++i){
        int t[stride];
        for(int j=0;j<stride;++j)t[j]=r[i*stride+j]%q;
        for(int j=d;j<stride;++j){t[j-d]-=58*t[j];t[j-d+1]-=t[j];}
        for(int j=0;j<d;++j)c[i].v[j]=mod(t[j]);
    }
    return c;
}
R operator/(const R& a,const R& b){
    int old=n;
    R x(b[0].inverse());
    for(int k=2;k/2<old;k*=2){
        n=min(k,old);
        x=x*(R(F(2))-b*x);
    }
    n=old;
    return a*x;
}
struct Pt {F x,y;};
struct T {R x,y,s;};
R A,B;
Pt plusfinite(Pt u,Pt v){
    F s=u.x==v.x?(3*u.x*u.x+A[0])/(2*u.y):(u.y-v.y)/(u.x-v.x);
    assert(u.x!=v.x||u.y==v.y);
    F x=s*s-u.x-v.x;
    return {x,s*(u.x-x)-u.y};
}
Pt times(Pt u,int m){
    if(m==1)return u;
    auto v=times(u,m/2);
    v=plusfinite(v,v);
    return m%2?plusfinite(v,u):v;
}
F miller(Pt u,Pt v,int m){
    if(m==1)return F(1);
    int a=m/2,b=m-a;
    Pt h=times(u,a),k=times(u,b);
    F f=miller(u,v,a)*miller(u,v,b);
    if(m==73){assert(h.x==k.x&&h.y==-k.y);return f*(v.x-h.x);}
    F s=a==b?(3*h.x*h.x+A[0])/(2*h.y):(h.y-k.y)/(h.x-k.x);
    return f*(v.y-h.y-s*(v.x-h.x))/(v.x+h.x+k.x-s*s);
}
T sum(const T& a,const T& b,bool dbl=false){
    R s=dbl?(3*(a.x*a.x)+A)/(2*a.y):(a.y-b.y)/(a.x-b.x);
    R x=s*s-a.x-b.x;
    return {x,s*(a.x-x)-a.y,a.s+b.s+s};
}
pair<T,T> mult(const T& a){
    T b=a,c=a;
    for(int j=1;j<=6;++j){
        b=sum(b,b,true);
        if(j==3)c=sum(b,a);
    }
    return {b,c};
}
vector<T> lift(Pt u){
    T t={R(u.x),R(u.y),R()};
    n=1;
    auto update=[&](){t.y=t.y+(t.x*t.x*t.x+A*t.x+B-t.y*t.y)/(2*t.y);};
    while(n<N){
        n=min(2*n,N);
        update();
        auto [b,c]=mult(t);
        t.x=t.x-(b.x-c.x)*t.y/(64*b.y-9*c.y);
        update();
    }
    auto [b,c]=mult(t);
    assert(t.y*t.y==t.x*t.x*t.x+A*t.x+B);
    assert(b.x==c.x&&b.y==(-1)*c.y);
    t.s=F(-73).inverse()*(b.s+c.s);
    vector<T> h={T(),t};
    for(int j=2;j<=37;++j)h.push_back(sum(h.back(),t,j==2));
    assert(h[36].x==h[37].x&&h[36].y==(-1)*h[37].y&&h[36].s==(-1)*h[37].s);
    for(int j=38;j<=72;++j){T x=h[p-j];h.push_back({x.x,(-1)*x.y,(-1)*x.s});}
    return h;
}
struct GP{Pt a{};bool infinity=true;};
GP add(GP a,GP b){
    if(a.infinity)return b;
    if(b.infinity)return a;
    if(a.a.x==b.a.x&&a.a.y==-b.a.y)return GP();
    return {plusfinite(a.a,b.a),false};
}
GP multP(GP a,Nat k){
    GP u;
    for(;k>0;k/=2){if(k%2!=0)u=add(u,a);a=add(a,a);}
    return u;
}
int linear[d][d];
void initF(){
    mpz_ui_pow_ui(Q.get_mpz_t(),q,d);
    F x;
    x.v[1]=1;
    assert(power(x,Q)==x);
    for(int i=0;i<q;++i)assert(power(i,d)+F(i+58)!=0);
    F f=1,z=frob(x);
    for(int i=0;i<d;++i){
        for(int j=0;j<d;++j)linear[i][j]=f.v[j];
        f=f*z;
    }
    assert(power(2,(Q-1)/2)==-1&&Q%8==5);
}
F sigma(const F& x){
    F y;
    for(int i=0;i<d;++i)for(int j=0;j<d;++j)y.v[j]+=linear[i][j]*x.v[i];
    for(int& a:y.v)a%=q;
    return y;
}
int trace(const F& z){
    // Newton sums of roots of X^37+X+58
    return mod(37*z.v[0]-36*z.v[36]);
}
int testT(int t){
    int a=1,b=0;
    for(int i=1;i<=37;++i){int c=a;a=red(-b);b=red(c+t*b);}
    assert(!b&&(a==1||a==72));
    return a;
}
Pt generate(int t){
    Nat tr=2,y=t;
    for(int i=2;i<=d;++i){Nat w=t*y-q*tr;tr=y;y=w;}
    Nat ord=Q+1-y;
    assert(ord%(p*p)==0);
    while(ord%p==0)ord/=p;
    F x;x.v[1]=1;
    for(int j=0;j<q;++j){
        x.v[0]=j;
        F z=x*x*x+A[0]*x+B[0];
        F r=power(z,(Q+3)/8);
        if(r*r!=z)r=r*power(2,(Q-1)/4);
        if(r*r!=z)continue;
        GP pt=multP(GP{{x,r},false},ord);
        if(pt.infinity)continue;
        while(true){
            GP u=multP(pt,p);
            if(u.infinity)return pt.a;
            pt=u;
        }
    }
    abort();
}
int chosen[basis][2],C[basis][g],H[g][g],rs[]={1,3,4,5,6,7,8};
int idx[p][p];
R E[num+1];
R neg(const R& a){return F(-1)*a;}
void run(int D,int j,int t){
    int W[N],expT[g],expL[g],expC[g];
    for(int& a:W)cin>>a;
    for(int& a:expT)cin>>a;
    for(int& a:expL)cin>>a;
    for(int& a:expC)cin>>a;
    assert(cin);
    int delta=testT(t)==1?1:2;
    n=N;
    R var{F(j)};var[1]=1;
    R k=var/(var-R(F(1728)));
    if(delta==2)t=-t;
    assert(testT(t)==1);
    A=F(-3*delta*delta)*k;B=F(-2*delta*delta*delta)*k;
    cout<<"D="<<D<<" j="<<j<<" twist="<<delta<<" trace="<<t<<flush;
    Pt u=generate(t),v={sigma(u.x),sigma(u.y)};
    assert(v.y*v.y==v.x*v.x*v.x+A[0]*v.x+B[0]);
    GP w=add(multP(GP{v,false},red(t)),GP{{u.x,-u.y},false});
    assert(!w.infinity&&w.a.x==sigma(v.x)&&w.a.y==sigma(v.y));
    F ep=-miller(u,v,p)/miller(v,u,p);
    assert(ep!=1&&power(ep,p)==1&&ep==F(ep.v[0]));
    int ch[p];F z=1;
    for(int i=0;i<p;++i){ch[i]=z.v[0];z=z*ep;}
    cout<<" pairing="<<ch[1]<<" baseX="<<u.x<<flush;
    auto U=lift(u),V=lift(v);
    int a0=1;while(a0<p&&red((t*t-4)*a0*a0)!=5)++a0;
    assert(a0<p);
    int a=red(-a0*t),b=red(-2*a0),c=red(2*a0);
    cout<<" J="<<a<<","<<b<<","<<c<<flush;
    vector<pair<int,int>> reps;
    for(auto& rr:idx)fill_n(rr,p,0);
    for(int i=0;i<p;++i)for(int l=0;l<p;++l)if((i||l)&&!idx[i][l]){
        int start=1+d*reps.size();
        reps.emplace_back(i,l);
        R e=!i?V[l].s:!l?U[i].s:U[i].s+V[l].s+(U[i].y-V[l].y)/(U[i].x-V[l].x);
        int h=i,k=l;
        for(int f=0;f<d;++f){
            assert(start+f<=num&&!idx[h][k]);
            idx[h][k]=start+f;idx[red(-h)][red(-k)]=-(start+f);
            E[start+f]=e;
            for(auto& x:e.a)x=sigma(x);
            int old=h;h=red(-k);k=red(old+t*k);
        }
        assert(h==i&&k==l&&e==E[start]);
    }
    assert(reps.size()==72);
    cout<<" representatives="<<reps.size()<<flush;
    int comb[3][9][p]={};
    R scale=R(F(1))/(F(12*delta)*var);
    for(auto [i,l]:reps){
        int x=red(a*i+b*l),y=red(c*i-a*l);
        int m=red(i*y-l*x);
        R aa=scale*E[idx[i][l]];
        for(int r:rs){
            R bb;
            for(int s:{1,-1}){
                int k=idx[red(r*i+s*x)][red(r*l+s*y)];
                assert(k);
                bb=bb+(k<0?neg(E[-k]):E[k]);
            }
            R product=aa*bb;
            int logval=0;
            for(int k=0;k<N;++k)logval+=trace(product[k])*W[k];
            comb[0][r][m]+=trace(product[0]);
            comb[1][r][m]+=mod(logval);
            comb[2][r][m]+=trace(product[q-1]);
        }
    }
    int predictions[3][g]={};dump<<D<<" "<<j<<" 0 0";
    for(int i=0;i<basis;++i){
        int r=chosen[i][0],w=chosen[i][1];
        for(int k=0;k<3;++k){
            int x=0;
            for(int m=1;m<p;++m)x+=2*comb[k][r][m]*(ch[red(m*w)]+ch[red(-m*w)]);
            if(k==0)dump<<" "<<mod(x)<<" 0";
            for(int h=0;h<g;++h)predictions[k][h]+=mod(x)*C[i][h];
        }
    }
    for(int i=0;i<g;++i){
        int x=0;
        for(int j=0;j<g;++j)x+=mod(predictions[0][j])*H[j][i];
        assert(mod(x)==mod(predictions[2][i]));
        assert(mod(predictions[0][i])==expT[i]&&mod(predictions[1][i])==expL[i]&&mod(predictions[2][i])==expC[i]);
    }
    dump<<endl;cout<<" PASS log";
    for(int x:predictions[1])cout<<" "<<mod(x);
    cout<<endl;
}
int main(){
    initF();
    for(auto& x:chosen)cin>>x[0]>>x[1];
    for(auto& x:C)for(auto& y:x)cin>>y;
    for(auto& x:H)for(auto& y:x)cin>>y;
    int D,j,t,count=0;
    while(cin>>D>>j>>t){run(D,j,t);++count;}
    assert(count==7);
}
