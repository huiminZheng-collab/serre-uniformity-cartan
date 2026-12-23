// Exact simultaneous Tate cusp expansions. 2-prime integer convolutions.
#include <bits/stdc++.h>
using namespace std;
using L=long long;
const int P=998244353,Q=1004535809,R=293;
int expm(L a,int n,int p){L b=1;for(;n;n>>=1,a=a*a%p)if(n&1)b=b*a%p;return b;}
int mod(int a){return (a%73+73)%73;}
int red(int a){return (a%293+293)%293;}
int z(int i){return expm(16,mod(i),293);}
template<int p>void ntt(int *a,int n,bool inv){
 for(int i=1,j=0;i<n;i++){
  int k=n>>1;while(j&k){j^=k;k>>=1;}j^=k;if(i<j)swap(a[i],a[j]);
 }
 for(int d=1;d<n;d*=2){
   int r=expm(3,inv?p-1-(p-1)/(2*d):(p-1)/(2*d),p);
   assert(expm(r,d,p)==p-1);
   vector<int>w(d);w[0]=1;for(int i=1;i<d;i++)w[i]=L(w[i-1])*r%p;
   for(int i=0;i<n;i+=2*d)for(int j=0;j<d;j++){
    int s=a[i+j],t=L(a[i+j+d])*w[j]%p;
    a[i+j]=s+t-(s+t>=p?p:0);a[i+j+d]=s-t+(s<t?p:0);
   }
 }
 if(inv){L u=expm(n,p-2,p);for(int i=0;i<n;i++)a[i]=a[i]*u%p;}
}
template<int p>struct Engine {
 int n,N; vector<int> arr;int *E(int u,int v){return &arr[(73*mod(u)+mod(v))*n];}
 Engine(int N):N(N),n(N<=2048?4096:8192),arr(73*73*n){
  for(int u=0;u<73;u++)for(int v=0;v<73;v++)if(u||v){
   int *a=E(u,v);
   a[0]=red(u?(2*u-73)*expm(146,291,293):(z(v)+1)*expm(2*z(v)-2,291,293));
   for(int s:{-1,1})for(int k=mod(s*u)?mod(s*u):73;k<N;k+=73)
     for(int i=1;i*k<N;i++)a[i*k]=red(a[i*k]-s*z(s*i*v));
   ntt<p>(a,n,false);
  }
 }
 vector<int> shell(int cusp,int b){
  vector<int> t(37*n);
  for(int u=0;u<=36;u++)for(int v=!u;v<(u?73:37);v++){
    int h=mod(v*v-5*u*u);h=min(h,73-h);assert(h);
    auto x=E(u,cusp*v),y=E(b*u+v,cusp*(b*v+5*u)),w=E(b*u-v,cusp*(b*v-5*u));
    int *s=&t[h*n];
    for(int k=0;k<n;k++)s[k]=(s[k]+L(x[k])*(y[k]+w[k]))%p;
  }
  for(int i=1;i<=36;i++)ntt<p>(&t[i*n],n,true);
  return t;
 }
};
void run(int N,int first,int last,const vector<pair<int,int>>&idx){
 Engine<P>U(N);Engine<Q>V(N);int n=U.n;
 L inv=expm(P,Q-2,Q);assert(P*inv%Q==1);
 for(int a=first;a<=last;a++){
  if(a==11&&N==1759)continue;
  vector<unsigned short>out(228*N);
  for(int b=1;b<=8;b++){
   if(none_of(idx.begin(),idx.end(),[&](auto c){return c.first==b;}))continue;
   auto x=U.shell(a,b),y=V.shell(a,b);
   for(int h=1;h<=36;h++)for(int i=n*h;i<n*h+N;i++){
     L exact=x[i]+((y[i]-x[i]+L(Q))*inv%Q)*P;
     assert(exact<=148LL*N*292*292);x[i]=exact%293;
   }
   for(int t=0;t<228;t++)if(idx[t].first==b){
     int k=idx[t].second;vector<int> T(N);
     for(int h=1;h<=36;h++){
       int c=2*(z(a*k*h)+z(-a*k*h))%293;
       for(int i=0;i<N;i++)T[i]+=x[h*n+i]*c;
     }
     for(int i=0;i<N;i++)out[t*N+i]=T[i]%293;
   }
  }
  ofstream f("logs/cusp"+to_string(a)+".bin",ios::binary);
  f.write((char*)out.data(),out.size()*2);assert(f);cout<<a<<" "<<N<<endl;
 }
}
int main(){
 vector<pair<int,int>> idx;int a,b;while(cin>>a>>b){assert(a>0&&a<=8);idx.emplace_back(a,b);}assert(idx.size()==228);
 run(1759,1,36,idx);run(2052,11,11,idx);
}
