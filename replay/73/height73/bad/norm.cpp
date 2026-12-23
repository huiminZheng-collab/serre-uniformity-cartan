// Specialized modular polynomials at CM roots via Faber functions and Newton.
// No tables of isogenies, ideal counts, or modular polynomials.
#include<gmpxx.h>
#include<vector>
#include<iostream>
#include<cassert>
#include<algorithm>
#include<cmath>
using namespace std;
using Z=mpz_class;
using V=vector<Z>;
const int prec=130, p=73,N=129601,R=600;
Z M;
Z red(const Z& a){Z b;mpz_mod(b.get_mpz_t(),a.get_mpz_t(),M.get_mpz_t());return b;}
Z inv(const Z& a){Z b;int ok=mpz_invert(b.get_mpz_t(),a.get_mpz_t(),M.get_mpz_t());assert(ok);return b;}
Z pack(const V&x,int n,int w){
    int k=min(n,(int)x.size());
    vector<unsigned long> a((size_t)w*k);
    for(int i=0;i<k;i++){
        assert(x[i]>=0 && x[i]<M);
        mpz_export(&a[w*i],nullptr,-1,sizeof(long),0,0,x[i].get_mpz_t());
    }
    Z r;mpz_import(r.get_mpz_t(),a.size(),-1,sizeof(long),0,0,a.data());return r;
}
V mul(const V&x,const V&y,int n){
    int w=(2*mpz_sizeinbase(M.get_mpz_t(),2)+19+63)/64;
    assert(sizeof(long)==8 && n<=N);
    Z z=pack(x,n,w)*pack(y,n,w);
    vector<unsigned long>a((size_t)n*w*2);
    mpz_export(a.data(),nullptr,-1,sizeof(long),0,0,z.get_mpz_t());
    V b(n);
    for(int i=0;i<n;i++){
        mpz_import(b[i].get_mpz_t(),w,-1,sizeof(long),0,0,&a[w*i]);
        b[i]=red(b[i]);
    }
    return b;
}
V recip(const V&a,int n){
    assert(a[0]==1);V b(1,1);
    while((int)b.size()<n){
        int r=min(n,(int)b.size()*2);
        V c=mul(b,a,r);
        for(auto&t:c)t=red(-t);
        c[0]=1;
        b=mul(c,b,r);
    }return b;
}
struct E {
    Z x,y;
    E(Z a=0,Z b=0):x(a),y(b){}
    E operator+(const E&z)const{return E(red(x+z.x),red(y+z.y));}
    E operator*(const E&z)const{return E(red(x*z.x+5*y*z.y),red(x*z.y+y*z.x));}
    E inverse()const{Z a=inv(x*x-5*y*y);return E(red(a*x),red(-a*y));}
    bool zero()const{return x==0 && y==0;}
};
E val(const vector<E>&u,E x){E z;for(auto i=u.rbegin();i!=u.rend();i++)z=z*x+*i;return z;}
E cm(int a,int b,int D){
    E x(a,b);vector<E> f;
    if(D==43)f={E(884736000),E(1)};
    else if(D==31)f={E(Z("1566028350940383")),E(Z("-58682638134")),E(39491307),E(1)};
    else f={E(Z("549755813888000000000")),E(Z("-41490055168000000")),E(Z("2691907584000")),E(1)};
    vector<E> df;for(int j=1;j<(int)f.size();j++)df.push_back(f[j]*E(j));
    for(int k=1;k<prec;k*=2)x=x+val(f,x)*val(df,x).inverse()*E(-1);
    assert(val(f,x).zero() && x.x%p==a && x.y%p==b);return x;
}
V series(){
    V e(N),d(N);e[0]=1;
    for(long i=1;i<N;i++){
        Z x=Z(240)*i*i*i;
        for(int j=i;j<N;j+=i)e[j]+=x;
    }
    // Jacobi triple product for Euler^3
    for(long i=0;i*(i+1)/2<N;i++)d[i*(i+1)/2]=red(Z(i%2?-1:1)*(2*i+1));
    for(int i=0;i<3;i++)d=mul(d,d,N);
    V J=mul(mul(e,mul(e,e,N),N),recip(d,N),N);
    assert(J[0]==1 && J[1]==744 && J[2]==196884 && J[3]==21493760);
    return J;
}
vector<E> faber(const V&J,E x){
    // 1 - t dlog (J-t*x)=(J-t*J')/(J-t*x)
    V A=J,B(N);A[1]=red(A[1]-x.x);
    for(int i=0;i<N;i++)B[i]=red((1-i)*J[i]);
    vector<E> G(N);
    if(!x.y){
        V z=mul(B,recip(A,N),N);
        for(int i=0;i<N;i++)G[i]=E(z[i]);
    }else{
        V f=mul(A,A,N);f[2]=red(f[2]-5*x.y*x.y);
        V d=mul(B,recip(f,N),N),z=mul(A,d,N);
        for(int i=1;i<N;i++)G[i]=E(z[i],red(d[i-1]*x.y));
    }
    G[0]=E(0);assert(G[1].x==red(x.x-744) && G[1].y==x.y);
    return G;
}
vector<V> C;
vector<E> spec(const vector<E>&G,int m){
    vector<int> div;
    int r=0;for(int i=1;i<=m;i++)if(m%i==0)div.push_back(i),r+=i;
    assert(r<=R && r*m<N);
    vector<E> t(r+1),s(r+1),a(r+1);t[0]=E(r);
    for(int d:div)for(int k=d;k<=r;k+=d)t[k]=t[k]+G[k*m/d/d]*E(d);
    a[0]=E(1);
    for(int k=1;k<=r;k++){
        Z x=0,y=0;
        for(int i=0;i<=k;i++)x+=C[k][k-i]*t[i].x,y+=C[k][k-i]*t[i].y;
        s[k]=E(red(x),red(y));
        x=y=0;
        for(int i=1;i<=k;i++){
            x-=s[i].x*a[k-i].x+5*s[i].y*a[k-i].y;
            y-=s[i].x*a[k-i].y+s[i].y*a[k-i].x;
        }
        E z(red(x),red(y));int h=k;
        if(k%p==0){
            assert(z.x%p==0 && z.y%p==0);
            z.x/=p;z.y/=p;h/=p;
        }
        a[k]=z*E(inv(h));
    }
    reverse(a.begin(),a.end());return a;
}
int main(){
    mpz_ui_pow_ui(M.get_mpz_t(),p,prec);
    V J=series();cerr<<"series ready\n";
    C.push_back(V(1,1));
    for(int i=1;i<=R;i++)C.push_back(mul(C.back(),J,R+1));
    vector<vector<E>> root(84);
    root[43]={cm(56,0,43)};
    root[31]={cm(9,0,31),cm(39,5,31),cm(39,68,31)};
    root[83]={cm(56,0,83),cm(39,5,83),cm(39,68,83)};
    for(int D:{43,31})for(int i=0;i<=(D==43?0:1);i++){
        auto G=faber(J,root[D][i]);cerr<<"Faber ready "<<D<<" "<<i<<"\n";
        for(int m=2;m<=229;m++){
            int u=sqrt(m);if(u*u==m || m%73==0)continue;
            auto f=spec(G,m);
            for(int B:{31,83})if(B!=D)for(int j=0;j<3;j++){
                E z=val(f,root[B][j]);assert(!z.zero());
                int v=0;while(z.x%p==0 && z.y%p==0){v++;z.x/=p;z.y/=p;}
                assert(v<prec-((int)f.size()-1)/p);
                cout<<D<<" "<<B<<" "<<m<<" "<<i<<" "<<j<<" "<<v<<" "<<z.x%p<<" "<<z.y%p<<"\n";
            }
        }
        cout<<flush;cerr<<"done "<<D<<" "<<i<<"\n";
    }
}
