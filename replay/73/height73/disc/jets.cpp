#include <fstream>
std::ofstream dump("jets_M.log");
// Independent supersingular jets at prime 293. Work solely over F_293[s]/(s*s-2).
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
struct F {
    int x,y;
    F(int a=0,int b=0):x(mod(a)),y(mod(b)){}
    bool operator==(F z)const{return x==z.x&&y==z.y;}
    bool operator!=(F z)const{return !(*this==z);}
    int id()const{return x+q*y;}
    F inverse()const{int h=invq[mod(x*x-2*y*y)];assert(h);return {x*h,-y*h};}
};
F operator+(F u,F v){return {u.x+v.x,u.y+v.y};}
F operator-(F u,F v){return {u.x-v.x,u.y-v.y};}
F operator-(F u){return {-u.x,-u.y};}
F operator*(F u,F v){return {u.x*v.x+2*u.y*v.y,u.x*v.y+u.y*v.x};}
F operator/(F u,F v){return u*v.inverse();}
istream& operator>>(istream& is,F& v){return is>>v.x>>v.y;}
ostream& operator<<(ostream& os,F v){return os<<v.x<<","<<v.y;}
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
    R r;
    for(int i=0;i<n;++i){
        int x=0,y=0;
        for(int j=0;j<=i;++j){
            F z=a[j],w=b[i-j];
            x+=z.x*w.x+2*z.y*w.y;y+=z.x*w.y+z.y*w.x;
        }
        r[i]={x,y};
    }
    return r;
}
R operator/(const R& a,const R& b){
    R r;
    auto inv=b[0].inverse();
    for(int i=0;i<n;++i){
        int x=a[i].x,y=a[i].y;
        for(int j=0;j<i;++j){
            F z=r[j],w=b[i-j];
            x-=z.x*w.x+2*z.y*w.y;y-=z.x*w.y+z.y*w.x;
        }
        r[i]=F(x,y)*inv;
    }
    return r;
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
F sq[q*q]; bool ok[q*q];
pair<Pt,Pt> points(){
    bool first=true;
    set<int> xs;
    Pt u={},v={};
    int count=1;
    bool done=false;
    for(int j=0;j<q*q;++j){
        F x(j/q,j%q),r=x*x*x+A[0]*x+B[0];
        if(!ok[r.id()])continue;
        count+=1+(r!=0);
        if(done||r==0)continue;
        Pt a=plusfinite({x,sq[r.id()]},{x,sq[r.id()]});
        if(a.y==0)continue;
        a=plusfinite(a,a);
        if(first){
            u=a;
            for(int i=1;i<=36;++i)xs.insert(times(u,i).x.id());
            first=false;
        }else if(!xs.count(a.x.id())){v=a;done=true;}
    }
    assert(count==(q-1)*(q-1)&&done);
    return {u,v};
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
R E[num+1],L[num+1],scaled[num+1];
int idx[p][p],ii[num+1],kk[num+1],chosen[basis][2],basisM[basis][g],H[g][g];
int S[9][37][g],rs[]={1,3,4,5,6,7,8};
struct Row{F a[g],l[g];};
using Key=array<int,4>;
Key key(const F* list){return {list[0].id(),list[1].id(),list[2].id(),list[3].id()};}
void init(){
    for(int i=1;i<q;++i)for(int j=1;j<q;++j)if(i*j%q==1)invq[i]=j;
    for(int i=0;i<q;++i)for(int j=0;j<q;++j){F v(i,j);sq[(v*v).id()]=v;ok[(v*v).id()]=true;}
    int k=0;
    for(int a=0;a<p;++a)for(int b=0;b<p;++b)if((a||b)&&!idx[a][b]){
        ++k;
        idx[a][b]=k;idx[red(-a)][red(-b)]=-k;ii[k]=a;kk[k]=b;
    }
    assert(k==num);
    for(auto& x:chosen)cin>>x[0]>>x[1];
    for(auto& x:basisM)for(auto& y:x)cin>>y;
    for(auto& x:H)for(auto& y:x)cin>>y;
}
int pre(F j,F d){
    n=N;
    R var(j);var[1]=1;
    R k=var/(var-R(F(1728)));
    A=(-3*d*d)*k; B=(-2*d*d*d)*k;
    auto [u,v]=points();
    F ep=-miller(u,v,p)/miller(v,u,p);
    F e=1;
    int ch[p];
    for(int i=0;i<p;++i){ch[i]=e.x;e=e*ep;}
    assert(!ep.y&&ep!=1&&e==1);
    auto U=lift(u),V=lift(v);
    for(int t=1;t<=num;++t){
        int a=ii[t],b=kk[t];
        E[t]=!a?V[b].s:!b?U[a].s:U[a].s+V[b].s+(U[a].y-V[b].y)/(U[a].x-V[b].x);
    }
    for(int r:rs)for(int m=1;m<=36;++m)for(int h=0;h<g;++h){
        int x=0;
        for(int a=0;a<basis;++a)if(chosen[a][0]==r){
            int w=m*chosen[a][1]%p;
            x+=2*(ch[w]+ch[p-w])*basisM[a][h];
        }
        S[r][m][h]=mod(x);
    }
    cout<<" P="<<u.x<<"/"<<u.y<<" Q="<<v.x<<"/"<<v.y<<" ep="<<ep.x<<flush;
    return ep.x;
}
F at(int t,int i){return t<0?-E[-t][i]:E[t][i];}
F contract(int t,int u,int cutoff){
    int x=0,y=0;
    for(int i=0;i<cutoff;++i){
        F a=L[t][i],b=E[abs(u)][i];
        x+=a.x*b.x+2*a.y*b.y;y+=a.x*b.y+a.y*b.x;
    }
    F z(x,y);
    return u<0?-z:z;
}
void combine(const F (&b)[9][37],F *out,int lim){
    for(int h=0;h<lim;++h){
        int x=0,y=0;
        for(int r:rs)for(int m=1;m<=36;++m){
            int a=S[r][m][h];
            x+=a*b[r][m].x;y+=a*b[r][m].y;
        }
        out[h]=F(x,y);
    }
}
void run(int D,F j,int twist,vector<Row>& rows,R W){
    cout<<"D="<<D<<" j="<<j<<flush;
    F d=twist?F(0,1):F(1);
    int ep=pre(j,d);
    R var(j);var[1]=1;
    R scale=R(F(1))/((12*d)*var);
    R rev;
    for(int i=0;i<N;++i)rev[N-1-i]=W[i];
    R front=scale*rev;
    for(int t=1;t<=num;++t){
        R a=front*E[t];scaled[t]=scale*E[t];
        for(int i=0;i<N;++i)L[t][i]=a[N-1-i];
    }
    map<Key,int> look;
    int count=0;
    for(auto& x:rows)look[key(x.a)]=count++;
    assert(count==(int)look.size());
    set<int> hit;
    int changed=0,first=0;
    for(int a=0;a<p;++a)for(int b=1;b<=36;++b){
        int c=0;
        while((c*b+a*a)%p!=5)++c;
        F baseS[9][37],v[g],logs[g],omitted[g],car[g];
        int f[num+1],h[num+1],m[num+1];
        for(int t=1;t<=num;++t){
            int i=ii[t],k=kk[t],x=red(a*i+b*k),y=red(c*i-a*k);
            int r0=red(i*y-k*x);int w=min(r0,p-r0);
            f[t]=x;h[t]=y;m[t]=w;
            for(int r:rs){
                int plus=idx[red(r*i+x)][red(r*k+y)],minus=idx[red(r*i-x)][red(r*k-y)];
                baseS[r][w]=baseS[r][w]+E[t][0]*(at(plus,0)+at(minus,0));
            }
        }
        combine(baseS,v,4);
        for(int i=0;i<4;++i)v[i]=v[i]*scale[0];
        if(!look.count(key(v)))continue;
        int ix=look.at(key(v));
        auto& wanted=rows[ix];
        assert(hit.insert(ix).second);
        dump<<D<<" "<<j.x<<" "<<j.y<<" "<<ix;
        int ch[p];ch[0]=1;
        for(int i=1;i<p;++i)ch[i]=ch[i-1]*ep%q;
        for(auto [r,w]:chosen){
            F h;
            for(int m=1;m<=36;++m)h=h+F(2*(ch[red(w*m)]+ch[red(-w*m)]))*baseS[r][m];
            dump<<" "<<h.x<<" "<<h.y;
        }
        dump<<endl;
        combine(baseS,v,g);
        for(int i=0;i<g;++i){v[i]=v[i]*scale[0];assert(v[i]==wanted.a[i]);}
        F B0[9][37],B1[9][37],B2[9][37];
        for(int t=1;t<=num;++t){
            int i=ii[t],k=kk[t],w=m[t];
            const R& term=scaled[t];
            for(int r:rs)for(int sign:{1,-1}){
                int u=idx[red(r*i+sign*f[t])][red(r*k+sign*h[t])];
                B0[r][w]=B0[r][w]+contract(t,u,N);
                int x=0,y=0,z=0,s=0;
                for(int l=0;l<N;++l){
                    F e=term[N-1-l],b=E[abs(u)][l];
                    x+=e.x*b.x+2*e.y*b.y;y+=e.x*b.y+e.y*b.x;
                    if(l<N-1){
                        F h0=term[N-2-l];
                        z+=h0.x*b.x+2*h0.y*b.y;s+=h0.x*b.y+h0.y*b.x;
                    }
                }
                B1[r][w]=B1[r][w]+(u<0?-F(x,y):F(x,y));
                B2[r][w]=B2[r][w]+(u<0?-F(z,s):F(z,s));
            }
        }
        combine(B0,logs,g);combine(B1,omitted,g);combine(B2,car,g);
        for(int k=0;k<g;++k){
            if(logs[k]!=wanted.l[k])cerr<<"FAIL "<<k<<" got "<<logs[k]<<" expected "<<wanted.l[k]<<endl;
            assert(logs[k]==wanted.l[k]);
            F h0;
            for(int i=0;i<g;++i)h0=h0+v[i]*H[i][k];
            assert(h0==F(car[k].x,-car[k].y));
            F diff=W[N-1]*omitted[k];
            changed+=diff!=0;
            if(!ix&&!k)first=diff.x;
        }
        cout<<" ["<<ix<<"="<<a<<","<<b<<","<<c<<"]"<<flush;
    }
    cout<<" matched="<<hit.size()<<" logs affected by truncation="<<changed<<" delta0.real="<<first<<endl;
    assert(hit.size()==rows.size());
}
int main(){
    init();
    int D,count,twist,total=0;F j;
    while(cin>>D>>j>>twist>>count){
        R W;
        for(auto& x:W.a)cin>>x;
        vector<Row> rows(count);
        for(auto& r:rows){for(auto& a:r.a)cin>>a;for(auto& b:r.l)cin>>b;}
        assert(cin);
        run(D,j,twist,rows,W);
        total+=count*(1+(j.y!=0));
    }
    cout<<"Total geometric="<<total<<endl;
    assert(total==349);
}
