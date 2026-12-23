// Recover all of R(X,X^q) via formal residues. No rational reconstruction or stored coefficients.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>
#include <iostream>
#include <gmpxx.h>
using namespace std;
using Z=uint64_t;
using V=vector<Z>;
constexpr int q=293,M=q*q,N=M+q,L=N+1;
static_assert(Z(L+2)*M*M<Z(1)<<60);
V mul(const V& a,const V& b,int n,int m=q){
    mpz_class u,v,w;
    mpz_import(u.get_mpz_t(),min<int>(n,a.size()),-1,sizeof(Z),0,0,a.data());
    mpz_import(v.get_mpz_t(),min<int>(n,b.size()),-1,sizeof(Z),0,0,b.data());
    w=u*v;
    mpz_fdiv_r_2exp(w.get_mpz_t(),w.get_mpz_t(),64UL*n);
    V z(n);
    mpz_export(z.data(),nullptr,-1,sizeof(Z),0,0,w.get_mpz_t());
    for(auto &t:z)t%=m;
    return z;
}
V inv(const V& a,int n,int m=q){
    assert(a[0]==1);
    V x{1};
    for(int k=2;k/2<n;k*=2){
        int s=min(n,k);
        V temp=mul(x,a,s,m);
        for(Z& y:temp)y=(m-y)%m;
        temp[0]=(temp[0]+2)%m;
        x=mul(x,temp,s,m);
    }
    V prod=mul(x,a,n,m);
    assert(prod.front()==1&&count(prod.begin(),prod.end(),0)==n-1);
    return x;
}
V tJ(){
    V e4(L+1),e6(L+1);
    e4[0]=e6[0]=1;
    for(Z d=1;d<=L;++d){
        Z c=d*d*d%M,r=240*c%M,s=(M-504*c*d*d%M)%M;
        for(int k=d;k<=L;k+=d){
            e4[k]=(e4[k]+r)%M;
            e6[k]=(e6[k]+s)%M;
        }
    }
    auto e43=mul(mul(e4,e4,L+1,M),e4,L+1,M);
    auto e62=mul(e6,e6,L+1,M);
    Z f=1;
    while((1728*f)%M!=1)++f;
    V del(L);
    for(int i=0;i<L;++i)del[i]=(M+e43[i+1]-e62[i+1])*f%M;
    return mul(e43,inv(del,L,M),L,M);
}
int main(){
    V J=tJ();
    assert(J[0]==1&&J[1]==744&&J[2]==196884%M&&J[3]==21493760%M);
    V power{1};
    auto s=J;
    for(int n=q;n;n/=2){
        if(n%2)power=mul(power,s,L,M);
        if(n>1)s=mul(s,s,L,M);
    }
    V c(L),g(L),h(L);
    for(int i=0;i<L;++i){
        auto d=(M+power[i]-(i%q==0?J[i/q]:0))%M;
        assert(d%q==0);
        c[i]=d/q;
        g[i]=((i%M==0?J[i/M]:0)+M-(i>=M-1?J[i-M+1]:0))%q;
        // Keep J at full precision for subsequent substitution t -> t^q.
        h[i]=i*J[i]%q;
    }
    for(auto & x:J)x%=q;
    V zin=inv(J,L);
    h=mul(h,zin,L);
    for(auto &r:h)r=(q-r)%q;
    h[0]=1;
    h=mul(h,mul(c,g,L),L);
    V z(L);
    copy_n(zin.begin(),L-1,z.begin()+1);
    vector<V> rows={V{1}};
    for(int b=1;b<=q+1;++b)rows.push_back(mul(z,rows.back(),q+2));
    V ans(L);
    for(int a=0;a<q;++a){
        V tail(q+2);
        for(int i=0;i<=q+1;++i)tail[i]=h[N-q*i];
        for(int b=0;a+q*b<=N;++b){
            Z x=0;
            for(size_t i=b;i<rows[b].size();++i)x+=tail[i]*rows[b][i];
            ans[a+q*b]=x%q;
        }
        if(a<q-1)h=mul(h,z,L);
    }
    for(Z x:ans) cout<<x<<"\n";
}
