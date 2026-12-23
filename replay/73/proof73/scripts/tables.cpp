// Rebuild complete good fibres from scratch. Compile with g++ -std=c++17 -O3 -lgmpxx -lgmp.
// All prime-field reductions are explicit. Uses no point, symbol or table files.
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;
int pw(int x,int n,int r){ int a=1; x=(x%r+r)%r;for(;n;n>>=1,x=x*x%r)if(n&1)a=a*x%r;return a; }
int mod(int a){return (a%73+73)%73;}
int wt(int a){return min(mod(a),mod(-a));}
using Row=array<int,17>;
using Mark=array<int,3>;
using Table=map<Row,string>;
mt19937 rng(137079);
template<int r,int n,int c,int b> struct Field{
 using F=Field;
 int v[n];
 Field(int a=0):v{}{v[0]=(a%r+r)%r;}
 bool operator==(const F& y)const{return !memcmp(v,y.v,sizeof(v));}
 bool operator!=(const F& y)const{return !(*this==y);}
 F operator+(const F& y)const{F z; for(int i=0;i<n;i++){int x=v[i]+y.v[i];z.v[i]=x-(x>=r?r:0);}return z;}
 F operator-(const F& y)const{F z; for(int i=0;i<n;i++){int x=v[i]-y.v[i];z.v[i]=x+(x<0?r:0);}return z;}
 F operator*(int h)const{F z;for(int i=0;i<n;i++)z.v[i]=v[i]*h%r;return z;}
 F operator*(const F& y)const{
   int t[2*n]={};
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)t[i+j]+=v[i]*y.v[j];
   for(int i=2*n-2;i>=n;--i){int h=t[i]%r; t[i-n]+=h*b;t[i-n+1]+=h*c;}
   F z;for(int i=0;i<n;i++)z.v[i]=t[i]%r;return z;
 }
 F powr(mpz_class k)const{F z=1,x=*this;while(k>0){if(mpz_odd_p(k.get_mpz_t()))z=z*x;x=x*x;k>>=1;}return z;}
 static inline mpz_class size;
 static inline vector<array<F,n>> maps;
 F fr(int i=0)const{F z;for(int j=0;j<n;j++)for(int k=0;k<n;k++)z.v[k]+=v[j]*maps[i][j].v[k];for(int &a:z.v)a%=r;return z;}
 static void initialize(){
   if(maps.size())return;
   mpz_ui_pow_ui(size.get_mpz_t(),r,n);
   F X;X.v[1]=1;
   assert(X.powr(size)==X);
   if(n==37)assert(X.powr(r)!=X);
   else {static_assert(n==4 || n==37);for(int i=0;i<r;i++)assert(X!=i && mod(1)==1 && (pw(i,4,r)-c*i-b)%r!=0);assert(X.powr(r*r)!=X);}
   // In degree 4 every proper orbit has length 1 or 2.
   maps.resize(6); F h=X.powr(r);
   for(int i=0;i<6;i++){maps[i][0]=1;for(int j=1;j<n;j++)maps[i][j]=maps[i][j-1]*h; h=h.fr(i);}
 }
 F conjprod()const{F x=fr(),u=1;for(int i=0,k=n-1;k;i++,k>>=1){if(k&1)u=u.fr(i)*x;x=x.fr(i)*x;}return u;}
 int norm()const{F a=conjprod()*(*this);assert(a==a.v[0]&&a!=0);return a.v[0];}
 F inv()const{F u=conjprod(),a=u*(*this);assert(a==a.v[0]&&a!=0);return u*pw(a.v[0],r-2,r);}
 F operator/(const F& y)const{return *this*y.inv();}
 static F random(){F x;for(int &a:x.v)a=rng()%r;return x;}
 F root()const{
   mpz_class m=size-1;int s=0;while(mpz_even_p(m.get_mpz_t())){s++;m>>=1;}
   F g;do{g=random().powr(m);}while(g.powr(1<<(s-1))!=-1);
   F u=powr((m+1)/2),v=powr(m);
   while(v!=1){int k=0;F y=v;while(y!=1){k++;y=y*y;assert(k<s);}
     F h=g.powr(1<<(s-1-k));u=u*h;g=h*h;v=v*g;s=k;}
   assert(u*u==*this);return u;
 }
 static void models(int j,int A,int B,int t,int z,const vector<int>&ls,const vector<Mark>&ms,set<Row>&result){
   initialize();
   F a=A,bb=B;
   struct Pt{F x,y;bool O=true; Pt(){} Pt(F x,F y):x(x),y(y),O(false){}};
   auto add=[&](Pt P,Pt Q,Pt S=Pt(),F* factor=nullptr){
     if(P.O)return Q;if(Q.O)return P;
     if(P.x==Q.x&&P.y+Q.y==0){if(factor)*factor=S.x-P.x;return Pt();}
     F h=P.x==Q.x?(P.x*P.x*3+a)/(P.y*2):(Q.y-P.y)/(Q.x-P.x);
     F x=h*h-P.x-Q.x;
     if(factor)*factor=(S.y-P.y-h*(S.x-P.x))/(S.x-x);
     return Pt(x,h*(P.x-x)-P.y);
   };
   mpz_class v=2,w=t;
   for(int i=0;i<n;i++){mpz_class h=t*w-r*v;v=w;w=h;}
   mpz_class co=(size+1-v);assert(co%5329==0);co/=5329;assert(co%73!=0);
   auto mul=[&](Pt P,mpz_class k){
     Pt R;while(k>0){if(mpz_odd_p(k.get_mpz_t()))R=add(R,P);k>>=1;P=add(P,P);}return R;
   };
   Pt P,Q;
   for(int trials=0;;trials++){
     assert(trials<200);
     F x=random(),u=x*x*x+a*x+bb;
     if(u==0 || pw(u.norm(),(r-1)/2,r)!=1)continue;
     P=mul(Pt(x,u.root()),co); if(P.O)continue;
     assert(mul(P,73).O&&P.y*P.y==P.x*P.x*P.x+a*P.x+bb);
     Q=Pt(P.x.fr(),P.y.fr());
     bool dep=false;Pt R=P;for(int i=1;i<=36;i++,R=add(R,P))if(R.x==Q.x)dep=true;
     if(!dep)break;
   }
   auto pairfun=[&](Pt U,Pt S){
     // Divisor function for 73 = 9*8+1 by f_{a+b}=f_a f_b l/v.
     map<int,pair<Pt,F>> M;M[1]={U,1};
     for(auto [i,k]:vector<pair<int,int>>{{1,1},{2,2},{4,4},{8,1},{9,9},{18,18},{36,36},{72,1}}){
       F f; Pt R=add(M[i].first,M[k].first,S,&f);
       M[i+k]={R,M[i].second*M[k].second*f};
     }
     assert(M[73].first.O);return M[73].second;
   };
   F E=F(0)-pairfun(P,Q)/pairfun(Q,P);
   int e=1;while(e<73&&E!=pw(z,e,r))e++;assert(e<73);
   // Enumerate only modulo sign and Frobenius. For n=4, sign lies in the orbit.
   Pt X[73],Y[73];for(int i=1;i<=72;i++){X[i]=add(X[i-1],P);Y[i]=add(Y[i-1],Q);}
   bool seen[73][73]={};seen[0][0]=true;
   vector<array<int,37>> S(ms.size()),V(ms.size()),C(ms.size());
   for(int i=0;i<73;i++)for(int k=0;k<73;k++)if(!seen[i][k]){
     int u=i,v=k;
     for(int d=0;d<n;d++){
       assert(!seen[u][v]);seen[u][v]=true;
       if(n==37)seen[mod(-u)][mod(-v)]=true;
       int tmp=mod(-v);v=mod(u+t*v);u=tmp;
     }
     assert(i==u&&k==v);
     Pt R=add(X[i],Y[k]);assert(!R.O);
     F x=R.x,y=R.y;
     // ψ3=(x-x(2R))*ψ2^2, ψ7=ψ5 ψ3^3−ψ2 ψ4^3.
     F D2=y*2,D3=(x-add(R,R).x)*D2*D2;
     F D4=D2*2*(x.powr(6)+a*x.powr(4)*5+bb*x.powr(3)*20-a*a*x*x*5-a*bb*x*4-bb*bb*8-a*a*a);
     F D5=D4*D2*D2*D2-D3*D3*D3,D7=D5*D3*D3*D3-D2*D4*D4*D4;
     int l=ls[D3.norm()],h=ls[D7.norm()];assert(l>=0&&h>=0);
     for(int id=0;id<(int)ms.size();id++){
       auto [A,B,D]=ms[id];int g=wt(e*(A*i*i+B*i*k+D*k*k));assert(g);
       int mult=n==37?2:1;
       S[id][g]+=l*mult;V[id][g]+=h*mult;C[id][g]+=n*mult;
     }
   }
   for(int id=0;id<(int)ms.size();id++){
     Row R;for(int k=2;k<=34;k+=2){
       int u=0,v=0;for(int i=1;i<=36;i++){assert(C[id][i]==148);u+=S[id][i]*pw(i,k,73);v+=V[id][i]*pw(i,k,73);}
       assert(!mod(mod(u)*(pw(7,72-2*k,73)-49)-mod(v)*(pw(3,72-2*k,73)-9)));
       R[k/2-1]=mod(u);
     } result.insert(R);
   }
 }
};
vector<Mark> marks(int t){
 // Trace-zero J=[[u,v],[w,-u]], w fixed up to sign. Test FJ=±JF.
 vector<Mark> ans;for(int w=1;w<=36;w++)for(int u=0;u<73;u++){
   int v=mod((5-u*u)*pw(w,71,73));
   for(int s:{-1,1})if(!mod(-w-s*v)&&!mod(u-s*(-u+t*v))&&!mod(u+t*w+s*u)&&!mod(v-t*u-s*(-w-t*u)))ans.push_back({w,mod(-2*u),mod(-v)});
 }
 assert((int)ans.size()==(!t?36:pw(t*t-4,36,73)==72));return ans;
}
template<int r,int z,int a,int b,int b4>void table(){
 vector<int>ls(r,-1);
 for(int u=1;u<r;u++)for(int i=0;i<73;i++)if(pw(u,(r-1)/73,r)==pw(z,i,r))ls[u]=i;
 Table ans;
 // Evaluate Tate leading factors pairwise for y and -y (same sign class).
 for(int d=1;d<=36;d++){
   Row R={};for(int k=2;k<=34;k+=2){
     int s=0;for(int y=1;y<=36;y++){
       auto pairunit=[&](int y){return ls[(r+1-pw(z,y,r))%r]+ls[(r+1-pw(z,73-y%73,r))%r];};
       s+=pw(-5*pw(d,71,73)*y*y,k,73)*(pairunit(3*y)-9*pairunit(y));
     } R[k/2-1]=mod(s);
   }assert(ans.emplace(R,"c"+to_string(d)).second);
 }
 int g=2;while(true){set<int>A;for(int i=0;i<r-1;i++)A.insert(pw(g,i,r));if(A.size()==r-1)break;g++;}
 map<int,int>hist;vector<int>ch(r,-1);ch[0]=0;for(int x=1;x<r;x++)ch[x*x%r]=1;
 for(int j=0;j<r;j++){
   int d=!j?gcd(6,r-1):j==1728%r?gcd(4,r-1):1;
   set<Row>got;int total=0;
   for(int h=0;h<d;h++){
     int m=(j*pw(1728-j,r-2,r))%r,A=!j?0:j==1728%r?pw(g,h,r):3*m%r,B=!j?pw(g,h,r):j==1728%r?0:2*m%r;
     int t=0;for(int x=0;x<r;x++)t-=ch[(((x*x+A)%r)*x+B)%r];
     assert(t*t<=4*r&&r+1+abs(t)<5329);
     auto M=marks(t);total+=M.size();if(M.empty())continue;
     if(!t)Field<r,4,1,b4>::models(j,A,B,t,z,ls,M,got);
     else {
       int i=0,k=1;for(int l=0;l<37;l++){int y=mod(-k);k=mod(i+t*k);i=y;}
       assert(!i&&(k==1||k==72));
       if(k==72){A=A*g%r*g%r;B=B*g%r*g%r*g%r;t=-t;M=marks(t);}
       Field<r,37,a,b>::models(j,A,B,t,z,ls,M,got);
     }
   }
   if(d>1)cerr<<r<<" j="<<j<<" sum="<<total<<" models="<<d<<" distinct="<<got.size()<<endl;
   assert(got.size()*d==total);hist[got.size()]++;
   for(auto R:got)assert(ans.emplace(R,to_string(j)).second);
 }
 for(auto [n,m]:hist)cerr<<r<<" fibre "<<n<<" x "<<m<<endl;
 cerr<<r<<" total "<<ans.size()<<endl;
 for(auto [R,j]:ans){cout<<r<<" "<<j;for(int x:R)cout<<" "<<x;cout<<"\n";}
 cout.flush();
}
int main(){table<293,16,2,45,4>();table<439,2,1,187,1>();}
