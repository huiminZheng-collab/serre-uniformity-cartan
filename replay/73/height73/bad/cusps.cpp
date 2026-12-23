// Exact simultaneous convolutions over Z via packed GMP integers.
#include<gmpxx.h>
#include<iostream>
#include<vector>
#include<fstream>
#include<cassert>
using namespace std;
using Z=mpz_class;
const int p=73,q=293,N=2052;
int mod(long a,int m=q){return (a%m+m)%m;}
int powq(int a,int e=q-2){int b=1;while(e--)b=mod(b*a);return b;}
Z pack(const vector<long>&a){
    vector<unsigned char> D(5*N);
    for(int i=0;i<N;i++){int t=mod(a[i]);D[5*i]=t&255;D[5*i+1]=t>>8;}
    Z z;mpz_import(z.get_mpz_t(),D.size(),-1,1,0,0,D.data());return z;
}
int main(){
    assert(sizeof(long)==8);
    int x,y;
    vector<pair<int,int>> chosen;
    while(cin>>x>>y)chosen.emplace_back(x,y);
    assert(chosen.size()==228);
    Z base;mpz_setbit(base.get_mpz_t(),40*N);
    Z offset=(base-1)/((1L<<40)-1)*(1L<<39);
    for(int a=1;a<=36;a++){
        int z[p];for(int i=0;i<p;i++)z[i]=powq(16,mod(a*i,p));
        vector<Z> e(p*p);
        vector<pair<int,int>> labels;
        for(int u=0;u<=36;u++)for(int v=!u;v<(u?p:37);v++){
            labels.emplace_back(u,v);
            vector<long>c(N);
            c[0]=u?(2*u-p)*powq(2*p):(z[v]+1)*powq(2*z[v]-2);
            for(int m=u?u:p;m<N;m+=p)for(int d=1;m*d<N;d++)c[m*d]-=z[mod(v*d,p)];
            for(int m=p-u;m<N;m+=p)for(int d=1;m*d<N;d++)c[m*d]+=z[mod(-v*d,p)];
            e[p*u+v]=pack(c);e[p*mod(-u,p)+mod(-v,p)]=-e[p*u+v];
        }
        auto get=[&](int i,int j)->const Z&{return e[p*mod(i,p)+mod(j,p)];};
        for(int b=1;b<=8;b++)if(b!=2){
            vector<Z> B(37);int counts[37]={};
            for(auto [u,v]:labels){
                int r=mod(v*v-5*u*u,p);r=min(r,p-r);assert(r);counts[r]++;
                B[r]+=get(u,v)*(get(b*u+v,b*v+5*u)+get(b*u-v,b*v-5*u));
            }
            vector<vector<int>>H(37,vector<int>(N));
            for(int r=1;r<=36;r++){
                assert(counts[r]==74);
                Z f=(B[r]+offset)&(base-1);
                vector<unsigned char>d(5*N);mpz_export(d.data(),nullptr,-1,1,0,0,f.get_mpz_t());
                for(int j=0;j<N;j++){
                    long t=0;for(int i=4;i>=0;i--)t=256*t+d[5*j+i];
                    t-=(1L<<39);assert(abs(t)<=148L*N*292*292);
                    H[r][j]=mod(t);
                }
            }
            for(auto [bb,k]:chosen)if(bb==b){
                vector<unsigned short> result(N);
                for(int j=0;j<N;j++){
                    long s=0;
                    for(int r=1;r<=36;r++)s+=2*(z[r*k%p]+z[mod(-r*k,p)])*H[r][j];
                    result[j]=mod(s);
                }
                cout.write((char*)result.data(),N*2);
            }
        }
        cerr<<"cusp "<<a<<"\n";
    }
}
