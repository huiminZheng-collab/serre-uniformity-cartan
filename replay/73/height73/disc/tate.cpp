#include <iostream>
#include <vector>
#include <cassert>
using namespace std;
constexpr int p=73,q=293,g=193,h=228;
int md(int i,int m=q){return (i%m+m)%m;}
int inv(int x,int m=q){for(int i=1;i<m;++i)if(md(i*x,m)==1)return i;assert(false);}
int id(int i,int j){return md(i,p)*p+md(j,p);}
int chosen[h][2];
int z[p],ans[g+1][h],rb[g+1][9][37];
void build(int a,int step,int kmax){
    int N=kmax*step;
    z[0]=1;
    for(int i=1;i<p;++i)z[i]=z[i-1]*16%q;
    assert(z[p-1]*16%q==1);
    int c[p];
    for(int i=0;i<p;++i)c[i]=z[i*a%p];
    for(auto& A:rb)for(auto& B:A)for(auto& C:B)C=0;
    vector<vector<int>> V(p*p,vector<int>(N+1));
    // Gather coefficients divisor-by-divisor, using oddness only for the final sum.
    for(int i=0;i<p;++i)for(int j=0;j<p;++j)if(i||j){
        auto& e=V[id(i,j)];
        e[0]=md(i?(2*i-p)*inv(2*p):(c[j]+1)*inv(2*c[j]-2));
        for(int u=1;u<=N;++u)if(u%p==i||md(-u,p)==i)
            for(int b=1;u*b<=N;++b)e[u*b]+=-(u%p==i)*c[b*j%p]+(md(-u,p)==i)*c[md(-b*j,p)];
        for(int& x:e)x=md(x);
    }
    for(int i=0;i<=36;++i)for(int j=i?0:1;j<(i?p:37);++j){
        int m=md(j*j-5*i*i,p);
        m=min(m,p-m);
        vector<pair<int,int>> nz;
        const auto& E=V[id(i,j)];
        for(int x=0;x<=N;++x)if(E[x])nz.emplace_back(x,E[x]);
        for(int r:{1,3,4,5,6,7,8}){
            const auto& U=V[id(r*i+j,r*j+5*i)];
            const auto& W=V[id(r*i-j,r*j-5*i)];
            for(int l=0;l<=kmax;++l){
                int sum=0;
                for(auto [x,t]:nz){
                    if(x>l*step)break;
                    sum+=t*(U[l*step-x]+W[l*step-x]);
                }
                rb[l][r][m]+=sum%q;
            }
        }
    }
    for(int j=0;j<h;++j){
        auto [r,w]=chosen[j];
        for(int k=0;k<=kmax;++k){
            int s=0;
            for(int i=1;i<=36;++i)s+=2*(c[i*w%p]+c[md(-i*w,p)])*(rb[k][r][i]%q);
            ans[k][j]=s%q;
        }
    }
}
void dump(int k,int fac=1){
    for(int i=0;i<h;++i)cout<<md(ans[k][i]*fac)<<" ";
    cout<<"\n";
}
int main(){
    for(auto& t:chosen)cin>>t[0]>>t[1];
    assert(cin);
    for(int a=1;a<=36;++a){build(a,1,0);dump(0);}
    build(1,1,g);
    for(int i=1;i<=g;++i)dump(i);
    for(int r:{2,5,13}){
        build(inv(r,p),r,g);
        for(int i=1;i<=g;++i)dump(i);
        build(r,1,g/r);
        for(int i=1;i<=g;++i)dump(i%r?0:i/r,i%r?0:r);
    }
}
