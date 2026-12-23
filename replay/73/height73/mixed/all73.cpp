// Direct unmarked p-support count even at v_p(M)=1, no Brandt matrix.
// Run "./all73 A B [min_m max_m]" for (A,B)=(43,31),(43,83),(31,83).
#define main unused_main
#include "norms.cpp"
#undef main
struct Mark { int l,chi,s1,s2; };
vector<Mark> sieve;
void setup(int a,int b){
 A=a;B=b;D=a*b;
 for(int a:{A,B})for(int i=1;i<a;i++)chara[a][i]=powr(i,(a-1)/2,a)==1?1:-1;
 int m=root(sq(229LL*Q2)*D/(4LL*P)); assert(m<70000000);
 vector<bool> composite(m+1);
 for(int l=2;l<=m;l++)if(!composite[l]){
    if(l<=m/l)for(int i=l*l;i<=m;i+=l)composite[i]=1;
    int chi=type(l);
    if(l<=2 || l==P || (chi==0 && l>Q)) continue;
    int s=chi?rt(D%l,l):0;
    L h=powr(2*P,l-2,l);
    sieve.push_back({l,chi,red(h*(s-1),l),red(-h*(s+1),l)});
 }
}
const int C=1<<17;
struct Score{unsigned long long rest;unsigned weight;int exp;};
void count73(int m) {
 L n=L(m)*Q2;
 L lim=D*sq(n);L hi=root(lim);
 int z=0;while(z*z%P!=D%P)z++;
 L low=(-hi-n)/2;
 L y0=low+red(n*(z-1)*((P+1)/2)-low,P);
 int size=((hi-n)/2-y0+P)/P;
 assert(size>0);
 vector<Score> row(size);
 // As n varies, first progressions for y0 + Pi are obtained by two mulmods.
 int bound=root(lim/(4*P));
 int first=0; while(first<int(sieve.size())&&sieve[first].l<4096&&sieve[first].l<=bound)first++;
 vector<Mark> small;
 for(int j=0;j<first;j++){
   auto [l,chi,s1,s2]=sieve[j];
   if(!chi&&n%l)continue;
   L h=powr(P,l-2,l);
   small.push_back({l,chi,red(n*s1-y0*h,l),red(n*s2-y0*h,l)});
 }
 for(int t=0;t<size;t+=C){
   int end=min(size,t+C);
   for(int i=t;i<end;i++){
     L y=y0+L(i)*P,x=n+2*y;
     L w=(lim-sq(x))/(4*P);
     int b=1;while(w%P==0)w/=P,b++;
     int u=b%2;
     if(w%2==0){
       int e=__builtin_ctzll(w);
       w>>=e;
       if(!type(2)){assert(e%2==0);u*=1+e/2;}
       else {assert(type(2)==-2); if((n|y)&1)u*=!(e%2);
         else {int c=__builtin_ctzll(n|y);u*=!(c%2||e%2);}
       }
     }
     row[i]={static_cast<unsigned long long>(w),unsigned(u),b};
   }
   for(auto [l,chi,s1,s2]:small){
     auto deal=[&](int s){
       for(int i=t+red(s-t,l);i<end;i+=l){
         auto &u=row[i];if(!u.weight)continue;
         int e=1; u.rest/=l;
         while(u.rest%l==0)u.rest/=l,e++;
         if(!chi){assert(e%2==0);u.weight*=1+e/2;}
         else if(abs(chi)==1)u.weight*=chi==1?e+1:!(e%2);
         else {
           int c=0;
           if(n%l==0){
             L N=n,Y=y0+L(i)*P;
             while(N%l==0&&Y%l==0)N/=l,Y/=l,c++;
           }
           assert(2*c<=e);
           u.weight*=chi==2?(e-c+1)*(c+1):!(c%2||e%2);
         }
       }
     };
     deal(s1);if(s1!=s2)deal(s2);
   }
 }
 for(size_t j=first;j<sieve.size();j++){
   auto [l,chi,s1,s2]=sieve[j];
   if(l>bound)break;
   // l > max{n prime factors,A,B,P}. inv(P) from l mod P.
   static int ip[P]={};
   int r=l%P;
   if(!ip[r])ip[r]=P-powr(r,P-2,P);
   L h=(L(l)*ip[r]+1)/P;
   auto large=[&](L d){
     for(int i=red(n*d-y0*h,l);i<size;i+=l){
       auto &u=row[i];if(!u.weight)continue;
       u.rest/=l;
       int e=1;
       if(u.rest>=unsigned(l))while(u.rest%l==0)u.rest/=l,e++;
       u.weight*=chi==2?e+1:!(e%2);
     }
   };
   large(s1);large(s2);
 }
 L subtotal[6]={},valid=0;
 for(const auto &u:row)if(u.weight){
    L mult=u.weight;
    if(u.rest>1){
       int chi=type(u.rest);assert(chi);
       if(chi<0)continue;
       mult*=2;
    }
    assert(u.exp==1||u.exp==3||u.exp==5);subtotal[u.exp]+=mult;valid++;
 }
 cout<<A<<' '<<B<<' '<<m<<" 2 "<<size<<' '<<valid<<' '<<subtotal[1]<<' '<<subtotal[3]<<' '<<subtotal[5]<<endl;
}
int main(int argc,char **argv){
 assert(argc==3||argc==5);
 setup(atoi(argv[1]),atoi(argv[2]));
 int lo=argc==5?atoi(argv[3]):2,hi=argc==5?atoi(argv[4]):229;
 for(int m=lo;m<=hi;m++)if(sq(root(m))!=m && m%P)count73(m);
}
