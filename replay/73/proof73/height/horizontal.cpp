// Exact integer sieve for the three pairs. No data files are used.
// Compile with g++ -O3 -std=c++17 horizontal.cpp -o horizontal
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Enable assertions
#endif
using Z=int64_t;
const Z p=73, q=293, K=p*p;
Z mod(Z a,Z b){return (a%b+b)%b;}
Z pw(Z a,Z n,Z b){Z t=1;for(a=mod(a,b);n;n/=2,a=a*a%b)if(n&1)t=t*a%b;return t;}
Z root(Z n){Z a=0,b=1;while(b*b<=n)b*=2;while(b>a+1){Z c=(a+b)/2;(c*c>n?b:a)=c;}return a;}
Z toroot(Z n,Z l){ // n square nonzero mod odd prime l
 Z d=l-1;while(d%2==0)d/=2;
 Z t=pw(n,(d+1)/2,l),z=2;
 if(t*t%l!=n%l){
   while(pw(z,(l-1)/2,l)==1)z++;
   // enumerate the 2-primary part of F_l^*
   Z w=pw(z,d,l);
   for(int j=0;j<(l-1)/d && t*t%l!=n%l;j++)t=t*w%l;
 }
 assert(t*t%l==n%l); return t;
}
struct Roots{Z l,u,v;}; // roots for i/n
struct Integer {
 Z rem,weight=1,obstructions=0,prime=0,b=0;
 void ideal(bool split,Z r,int e){
   if(split) weight*=e+1;
   else if(e%2) {obstructions++; prime=r; b=e;}
 }
};
struct Run {
 Z A,B,D,R,C,maxl;
 int ca[200]={},cb[200]={};
 vector<Roots> primes;
 array<int,q*q> fermat;
 Run(Z a,Z b):A(a),B(b),D(a*b){
   for(int i=1;i<a;i++)ca[i*i%a]=1;
   for(int i=1;i<b;i++)cb[i*i%b]=1;
   for(int i=1;i<a;i++)if(!ca[i])ca[i]=-1;
   for(int i=1;i<b;i++)if(!cb[i])cb[i]=-1;
   for(int i=0;i<q*q;i++)fermat[i]=(pw(i,q-1,q*q)-1)/q;
   for(R=1;R<2*K;R+=2)if((D-R*R)%(4*K)==0)break;
   assert(R<2*K);
   C=(D-R*R)/(4*K);
   Z n=229*q*q;
   maxl=root(D*n*n/(4*K)); // maximum sqrt of M/K
   vector<bool> composite(maxl+1,false);
   for(Z l=2;l<=maxl;l++)if(!composite[l]){
      for(Z j=l*l;j<=maxl;j+=l)composite[j]=true;
      if(l==2 || l==p)continue;
      int chi=ca[l%a]*cb[l%b];
      if(chi<0){if(l<=293)primes.push_back({l,-1,-1});continue;}
      Z inv=pw(2*K,l-2,l),r=chi==0?0:toroot(D,l);
      Z u=mod((r-R)*inv,l),v=mod((-r-R)*inv,l);
      assert(mod(C-R*u-K*u*u,l)==0 && mod(C-R*v-K*v*v,l)==0);
      primes.push_back({l,u,v});
   }
 }
 void strip(Integer &d,Z i,Z n,Z l){
   Z e=0;
   while(d.rem%l==0){++e;d.rem/=l;}
   if(l==p)e+=2; // restore full M, then use the horizontal length at p
   if(!e)return;
   int s=ca[l%A],t=cb[l%B];
   if(s*t<0){assert(e%2==0);d.ideal(true,l,e/2);}
   else if(s*t==0)d.ideal((s+t)>0,l,e);
   else{
     int u=0;
     if(l!=p)while(n%l==0 && i%l==0){u++;n/=l;i/=l;}
     assert(2*u<=e);
     d.ideal(s==1,l,u);d.ideal(s==1,l,e-u);
   }
 }
 void eval(Z m,Z n){
   Z limit=root(D*n*n), low=-(limit+R*n)/(2*K),hi=(limit-R*n)/(2*K);
   if(limit-R*n<0 && (limit-R*n)%(2*K))hi--;
   assert((R*n+2*K*low)>=-limit && R*n+2*K*(low-1)<-limit);
   assert((R*n+2*K*hi)<=limit && R*n+2*K*(hi+1)>limit);
   vector<Integer> batch(hi-low+1);
   Z top=0;
   for(Z i=low;i<=hi;i++){
      Z x=R*n+2*K*i,y=C*n*n-R*n*i-K*i*i;
      assert(y>0 && y*4*K==D*n*n-x*x);
      Integer&d=batch[i-low];d.rem=y;strip(d,i,n,2);strip(d,i,n,p);
      top=max(top,d.rem);
   }
   assert(top<(maxl+1)*(maxl+1));
   for(auto [l,u,v]:primes){
     if(l*l>top)break;
     Z a=n%l;
     if(!a)u=v=0;
     if(u<0)continue;
     for(Z r:{u,v}){
        for(Z i=low+mod(a*r-low,l);i<=hi;i+=l){
           Integer&d=batch[i-low];assert(d.rem%l==0);strip(d,i,n,l);
        }
        if(u==v)break;
     }
   }
   Z bad=0,other=0,unique=0;
   for(Z i=low;i<=hi;i++){
     Integer&d=batch[i-low];
     if(d.rem>1)strip(d,i,n,d.rem);
     assert(d.obstructions%2==1 && d.rem==1);
     if(d.obstructions!=1)continue;
     unique++;
     assert(d.prime!=q);
     if(d.prime==p)bad+=d.weight*((d.b-1)/2);
     else other+=d.weight*((d.b+1)/2)*fermat[d.prime%(q*q)];
   }
   cout<<A<<" "<<B<<" "<<m<<" "<<n<<" "<<batch.size()<<" "<<unique<<" "<<bad<<" "<<other%q<<" "<<(bad*fermat[p]+other)%q<<"\n";
 }
 void go(){for(Z m=2;m<=229;m++)if(m%p && root(m)*root(m)!=m)
   for(Z n:{m,m*q,m*q*q})eval(m,n);}
};
int main(){
  Run(43,31).go();Run(43,83).go();Run(31,83).go();
}
