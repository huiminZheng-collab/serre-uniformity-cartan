// Integer progression sieve for the three level-73 mixed packets, C++17.
// Independent arithmetic. Input is only the discriminants and the range.
// Run with argument 1 for unmarked counts (through m*q), 2 for all H.
#include <bits/stdc++.h>
using namespace std;
using L = long long;
const int P=73,Q=293,Q2=Q*Q;
int fm[Q2];
int red(L x, int r){return int((x%r+r)%r);}
L powr(L x,L e,L m){
 L u=1; for(;e;e/=2,x=x*x%m) if(e&1) u=u*x%m; return u;
}
L sq(L x) {return x*x;}
L root(L x){L t=sqrtl(x); while(sq(t)>x)t--;while(sq(t+1)<=x)t++;return t;}
int rt(int z,int r){ // Tonelli for an odd split prime
 if (z==0) return 0;
 int t=r-1,h=0;while(t%2==0)t/=2,h++;
 L x=powr(z,(t+1)/2,r);
 if(x*x%r==z)return x;
 int b=2;while(powr(b,(r-1)/2,r)!=r-1)b++;
 L c=powr(b,t,r),y=powr(z,t,r);
 while(y!=1){
    L w=y;int i=0;
    while(w!=1)w=w*w%r,i++;
    assert(i<h); L g=powr(c,1LL<<(h-i-1),r);
    c=g*g%r;x=x*g%r;y=y*c%r;h=i;
 }
 assert(x*x%r==z);return x;
}
struct Rule{int r,kind,root1,root2;};
int A,B,D,K;
int chara[100][100];
int type(L r){ // 0 F inert, +/-1 F ramified, +/-2 F split. Sign for L/F.
 int s=chara[A][r%A],t=chara[B][r%B];
 return s+t;
}
vector<Rule> rules;
void init(int a,int b,int k,int maxn){
 A=a;B=b;D=a*b;K=k;
 int m=root(sq(maxn)*D/(4LL*k)); assert(m<10000000);
 vector<bool> composite(m+1);rules.clear();
 for(int r=2;r<=m;r++)if(!composite[r]){
    if(r<=m/r)for(int i=r*r;i<=m;i+=r) composite[i]=1;
    int ty=type(r);
    if(r<=2 || r==P || (ty==0 && r>Q)) continue;
    int s=ty?rt(D%r,r):0;
    L h=powr(2*k,r-2,r); // y = n (±sqrt(D)-1)/2 modulo r
    rules.push_back({r,ty,red(h*(s-1),r),red(-h*(s+1),r)});
 }
}
struct Item{
 L rest;
 L weight=1;
 int bad=0,badexp=0;
 void loc(int r,int e,bool split){
    if(e==0)return;
    if(split)weight*=e+1;
    else if(e%2){
       if(bad) weight=0;
       bad=r;badexp=e;
    }
 }
 void take(int r,int ty,L n,L y){
    assert(rest%r==0);
    int e=0;do{rest/=r;e++;}while(rest%r==0);
    if(!ty){assert(e%2==0);loc(r,e/2,true);return;}
    if(abs(ty)==1){loc(r,e,ty>0);return;}
    int c=0;
    while(n%r==0 && y%r==0){n/=r;y/=r;c++;}
    assert(c<=e-c);loc(r,c,ty>0);loc(r,e-c,ty>0);
 }
};
L repcount=0;
void run(int m,int power){
 L n=m;for(int t=0;t<power;t++)n*=Q;
 L lim=D*sq(n); L hi=root(lim);
 // Select one of ±x by x/n modulo K, signed x in [-hi,hi].
 int z=0;while(z*z%K!=D%K)z++;
 L low=(-hi-n)/2; // integer ceiling
 L y0=low+red(n*(z-1)*((K+1)/2)-low,K);
 int count=(((hi-n)/2-y0)+K)/K;
 assert(count>=0);
 repcount+=count;
 vector<Item> row(count);
 for(int i=0;i<count;i++){
    L y=y0+L(i)*K,x=n+2*y;
    assert(x && abs(x)<=hi && (lim-sq(x))%(4*K)==0);
    L M=(lim-sq(x))/4;
    auto &u=row[i];u.rest=M;
    if(M%2==0)u.take(2,type(2),n,y);
    u.take(P,-2,n,y); // strip the FULL exponent
    if(K==P && u.bad!=P)u.weight=0;
 }
 for(auto [r,t,r1,r2]:rules){
    if(4LL*r*r*K>lim)break;
    if(t==0 && n%r)continue;
    // progression y0+Ki, constant independent of the choice of square root
    int shift=red(-y0*powr(K,r-2,r),r);
    auto sieve=[&](int rr){
       for(int i=red(L(rr)*n+shift,r);i<count;i+=r){
          if(row[i].weight)row[i].take(r,t,n,y0+L(i)*K);
       }
    };
    sieve(r1);if(n%r && r1!=r2)sieve(r2);
 }
 L hor=0,badcount=0,kernels=0,H=0,b1=0,b3=0,b5=0,h2=0,hram=0,hqsplit=0;
 for(int i=0;i<count;i++){
    auto u=row[i];if(!u.weight)continue;
    L w=u.rest;
    // The residual is one or a prime by the cutoff. Avoid an int cast.
    int ob=u.bad, e=u.badexp;
    if(w>1){
       int s=type(w); assert(s);
       if(s>0)u.weight*=2;
       else if(ob)continue;
       else {e=1;ob=-1;}
    }
    if(!ob)continue;
    L r=(ob==-1?w:ob);
    assert(r%Q && e%2);
    L len=(e+1)/2-(r==P);
    L val=len*u.weight;
    if(r==P){
       H+=val;kernels+=u.weight;
       assert(e==1||e==3||e==5);
       if(e==1)b1+=u.weight;
       if(e==3)b3+=u.weight;
       if(e==5)b5+=u.weight;
    }
    if(r==2)h2+=val;
    if(D%r==0)hram+=val;
    if(r!=P)hqsplit+=val;
    badcount++;
    hor=(hor+(val%Q)*fm[r%Q2])%Q;
 }
 assert(H==b3+2*b5 && kernels==b1+b3+b5);
 cout<<A<<' '<<B<<' '<<m<<' '<<power<<' '<<count<<' '<<badcount<<' '
     <<hor<<' '<<H<<' '<<kernels<<' '<<b1<<' '<<b3<<' '<<b5<<' '<<h2<<' '<<hram<<' '<<hqsplit<<'\n';
}
int main(int argc,char**argv){
 assert(argc==2);int how=atoi(argv[1]);assert(how==1||how==2);
 for(int i=0;i<Q2;i++)if(i%Q)fm[i]=int(powr(i,Q-1,Q2)-1)/Q;
 assert(fm[P]==138);
 for(int a:{31,43,83})for(int i=1;i<a;i++)chara[a][i]=powr(i,(a-1)/2,a)==1?1:-1;
 cout<<"a b m power candidates retained total_mod293 H73 kernels73 k1 k3 k5 h2 hram hother_than73\n";
 for(auto [a,b]:{pair{43,31},pair{43,83},pair{31,83}}){
    repcount=0;init(a,b,how==1?P:P*P,229*(how==1?Q:Q2));
    for(int m=2;m<=229;m++)if(m%P && sq(root(m))!=m)
       for(int pw=0;pw<=how;pw++)run(m,pw);
    cerr<<a<<' '<<b<<" representatives "<<repcount<<endl;
 }
 return 0;
}
