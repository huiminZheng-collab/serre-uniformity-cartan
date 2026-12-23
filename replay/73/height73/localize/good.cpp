// Independent reconstruction at 293. Inputs are p=73, q=293, z=16 and nu=5.
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;
#ifdef NDEBUG
#error assertions required
#endif
constexpr int p=73,q=293,z=16;
int rem(int x,int m=p){int r=x%m; return r<0?r+m:r;}
int pw(int x,int n,int m=p){int u=1; x=rem(x,m);while(n){if(n&1)u=u*x%m;x=x*x%m;n/=2;}return u;}
int inv(int x,int m=p){assert(rem(x,m));return pw(x,m-2,m);}
int logs[q];
int residue(int x){int l=logs[pw(x,(q-1)/p,q)];assert(l>=0);return l;}
int ecTrace(int a,int b){int t=0;for(int x=0;x<q;x++){
 int w=pw(x*x*x+a*x+b,(q-1)/2,q);t+=w==q-1?1:-w;
}assert(t*t<=4*q);return t;}
using Row=array<int,17>;
using Set=set<Row>;
map<Row,string> tab;
mt19937 rng(7987452);
template<int d> struct F{
 // T^d=U*T+V. Products reduced before field reduction have magnitude < 37*293^2.
 static constexpr int U=d==4?0:2, V=d==4?2:6;
 array<int,d> a{};
 F(int t=0){a[0]=rem(t,q);}
 bool operator==(const F &b)const{return a==b.a;}
 F operator-()const{F s;for(int i=0;i<d;i++)s.a[i]=a[i]?q-a[i]:0;return s;}
 F operator+(const F &b)const{F s;for(int i=0;i<d;i++)s.a[i]=(a[i]+b.a[i])%q;return s;}
 F operator-(const F &b)const{return *this+(-b);}
 F operator*(const F &b)const{
  int h[2*d-1]={};
  for(int i=0;i<d;i++)for(int j=0;j<d;j++)h[i+j]+=a[i]*b.a[j];
  for(int i=d;i<2*d-1;i++){h[i-d]+=V*h[i];h[i-d+1]+=U*h[i];}
  F s;for(int i=0;i<d;i++)s.a[i]=h[i]%q;return s;
 }
 F power(mpz_class n)const{
  F s=1,x=*this;while(n>0){if(mpz_odd_p(n.get_mpz_t()))s=s*x;x=x*x;n>>=1;}return s;
 }
 int asInt()const{assert(*this==F(a[0]));return a[0];}
 int gauss(F *u=nullptr)const{
  int m[d][d+1]={};m[0][d]=1;
  for(int i=0;i<d;i++)m[i][0]=a[i];
  for(int j=1;j<d;j++){
   int t=m[d-1][j-1];for(int i=1;i<d;i++)m[i][j]=m[i-1][j-1];
   m[0][j]=V*t%q;m[1][j]=(m[1][j]+U*t)%q;
  }
  int h=1;
  for(int j=0;j<d;j++){
   int i=j;while(i<d&&!m[i][j])i++;assert(i<d);
   if(i!=j){swap(m[i],m[j]);h=q-h;}
   h=h*m[j][j]%q;int w=inv(m[j][j],q);
   for(int k=j;k<=d;k++)m[j][k]=m[j][k]*w%q;
   for(int y=j+1;y<d;y++)if(m[y][j]){
    int r=q-m[y][j];for(int k=j;k<=d;k++)m[y][k]=(m[y][k]+r*m[j][k])%q;
   }
  }
  if(u){for(int i=d-1;i>=0;i--){
   int t=m[i][d];for(int j=i+1;j<d;j++)t-=m[i][j]*u->a[j];u->a[i]=rem(t,q);
  }assert(*this*(*u)==F(1));}assert(h);return h;
 }
 F operator/(const F &b)const{F v;b.gauss(&v);return *this*v;}
};
template<int d> struct Curve{
 using K=F<d>;
 struct Pt{K x,y;bool o;Pt():x(0),y(0),o(true){} Pt(K a,K b):x(a),y(b),o(false){}
 bool operator==(Pt v)const{return x==v.x&&y==v.y&&o==v.o;}};
 K a,b,T;int t;mpz_class n;
 Curve(int A,int B,int r):a(A),b(B),t(r){
  T.a[1]=1;mpz_ui_pow_ui(n.get_mpz_t(),q,d);
  static bool tested=false;if(!tested){
   K R=T;for(int k=1;k<=d;k++){R=R.power(q);if(k==d)assert(R==T);if(k==d/(d==4?2:37))(R-T).gauss();}
   tested=true;
   cerr<<"Irreducible d="<<d<<" U="<<K::U<<" V="<<K::V<<'\n';
  }
 }
 Pt add(Pt P,Pt Q,K *lambda=nullptr){
  if(P.o)return Q;if(Q.o)return P;
  if(P.x==Q.x&&P.y==-Q.y)return {};
  K l=P==Q?(K(3)*P.x*P.x+a)/(P.y+P.y):(P.y-Q.y)/(P.x-Q.x);
  if(lambda)*lambda=l;
  K x=l*l-P.x-Q.x;return {x,l*(P.x-x)-P.y};
 }
 Pt times(Pt P,mpz_class c){
  Pt R;while(c>0){if(mpz_odd_p(c.get_mpz_t()))R=add(R,P);P=add(P,P);c>>=1;}return R;
 }
 Pt frob(Pt P){return {P.x.power(q),P.y.power(q)};}
 K pairfn(Pt P,Pt Q){
  map<int,pair<Pt,K>> rec;rec[1]={P,1};
  for(auto [i,j]:vector<pair<int,int>>{{1,1},{2,1},{3,3},{6,3},{9,9},{18,18},{36,36},{72,1}}){
   auto [R,f]=rec.at(i);auto [S,g]=rec.at(j);
   K l;Pt V=add(R,S,&l);
   K ratio=V.o?Q.x-R.x:(Q.y-R.y-l*(Q.x-R.x))/(Q.x-V.x);
   rec[i+j]={V,f*g*ratio};
  }
  assert(rec[73].first.o);return rec[73].second;
 }
 Pt get(){
  mpz_class s=2,r=t;for(int i=0;i<d;i++){mpz_class h=t*r-q*s;s=r;r=h;}
  mpz_class co=(n+1-s)/(p*p);assert(co*p*p==n+1-s&&co%p!=0);
  int v=0;mpz_class h=n-1;while(h%2==0)v++,h/=2;
  K nu=d==4?T:K(2);K omega=nu.power(h);assert(omega.power(1<<(v-1))==K(-1));
  for(int k=0;k<200;k++){
   K x;for(int &u:x.a)u=rng()%q;
   K w=x*x*x+a*x+b;if(w==K(0))continue;
   K y=w.power((h+1)/2);
   bool found=false;for(int j=0;j<(1<<(v-1));j++){
    if(y*y==w){found=true;break;}y=y*omega;
   }
   if(!found)continue;
   Pt P=times(Pt(x,y),co);if(P.o)continue;
   assert(P.y*P.y==P.x*P.x*P.x+a*P.x+b&&times(P,p).o);
   Pt Q=frob(P);
   if(t==0&&(Q==times(P,27)||Q==times(P,46)))continue;
   assert(add(P,frob(Q))==times(Q,rem(t)));return P;
  }abort();
 }
 vector<Row> read(){
  Pt P=get(),Q=frob(P);
  Pt A[p],B[p];
  for(int i=1;i<p;i++){A[i]=add(A[i-1],P);B[i]=add(B[i-1],Q);assert(!(A[i]==Q));}
  K eps=-pairfn(P,Q)/pairfn(Q,P);int e=logs[eps.asInt()];assert(e>0);
  bool seen[p][p]={};seen[0][0]=true;
  struct datum{int x,y,v;};vector<datum> mass;
  for(int x=0;x<p;x++)for(int y=0;y<p;y++)if(!seen[x][y]){
   int i=x,j=y;
   for(int r=0;r<d;r++){
    assert(!seen[i][j]);seen[i][j]=true;
    int k=rem(-j);j=rem(i+t*j);i=k;
   }assert(i==x&&j==y);
   Pt W=add(A[x],B[y]);K X=W.x;
   assert(W.y*W.y==X*X*X+a*X+b);
   K psi=K(3)*X*X*X*X+K(6)*a*X*X+K(12)*b*X-a*a;
   int h=psi.gauss();if(mass.empty())assert(psi.power((n-1)/(q-1))==K(h));
   mass.push_back({x,y,residue(h)});
  }
  assert(mass.size()*d==p*p-1);
  vector<Row> out;
  for(int i=1;i<=36;i++)for(int j=0;j<p;j++){
   int k=rem((j*j-20)*inv(4*i));int sign=t==0?-1:1;
   if(rem(k-sign*i)||rem(2*k*t-(sign+1)*j)||rem(i-j*t+k*t*t-sign*k))continue;
   int u[p]={},sizes[p]={};
   for(auto [x,y,v]:mass){
    int h=rem(e*(i*x*x+j*x*y+k*y*y));int w=min(h,p-h);assert(w);
    u[w]+=v;sizes[w]+=d;
   }
   Row vals={};
   for(int w=1;w<=36;w++){
    assert(sizes[w]==148);
    for(int m=0;m<17;m++)vals[m]=(vals[m]+u[w]*pw(w,2*m+2))%p;
   }out.push_back(vals);
  }
  assert(out.size()==(t?1:36));return out;
 }
};
int main(){
 fill(logs,logs+q,-1);for(int i=0;i<p;i++){int x=pw(z,i,q);assert(logs[x]==-1);logs[x]=i;}
 for(int i=1;i<=36;i++){
  Row r={};for(int m=0;m<17;m++)for(int u=1;u<p;u++){
   int n=rem(-5*inv(i)*u*u);
   r[m]=rem(r[m]+pw(n,2*m+2)*(residue(1-pw(z,3*u,q))-9*residue(1-pw(z,u,q))));
  }assert(tab.emplace(r,"c"+to_string(i)).second);
 }
 map<int,int> fibers;map<int,int> fields;
 assert(pw(2,146,q)==q-1&&pw(2,4,q)!=1);
 for(int j=0;j<q;j++){
  vector<pair<int,int>> models;
  if(!j)models={{0,1},{0,2}};
  else if(j==1728%q)models={{1,0},{2,0},{4,0},{8,0}};
  else{int v=rem(j*inv(1728-j,q),q);models={{3*v%q,2*v%q}};}
  Set distinct;int count=0;
  for(auto [a,b]:models){
   assert(rem((1728-j)*4*pw(a,3,q)-27*j*pw(b,2,q),q)==0);
   int t=ecTrace(a,b);
   if(t&&pw(t*t-4,36)!=72)continue;
   // Choose the quadratic twist where Frobenius has odd order for irreducible trace.
   if(t){int x=1,y=0;for(int i=0;i<37;i++){int w=rem(-y);y=rem(x+t*y);x=w;}
    assert(y==0&&(x==1||x==72));if(x==72){a=4*a%q;b=8*b%q;t=-t;assert(ecTrace(a,b)==t);}
   }
   fields[t?37:4]++;
   vector<Row> v=t?Curve<37>(a,b,t).read():Curve<4>(a,b,t).read();
   count+=v.size();distinct.insert(v.begin(),v.end());
  }
  if(models.size()>1)cerr<<"special j="<<j<<" fixed count sum="<<count<<" twists="<<models.size()<<" rows="<<distinct.size()<<'\n';
  assert(distinct.size()*models.size()==count);fibers[distinct.size()]++;
  for(auto r:distinct)assert(tab.emplace(r,to_string(j)).second);
 }
 for(auto [d,c]:fields)cerr<<"d="<<d<<" computations="<<c<<'\n';
 for(auto [r,c]:fibers)cerr<<"fiber size="<<r<<" count="<<c<<'\n';
 for(auto [r,j]:tab){cout<<j;for(int x:r)cout<<' '<<x;cout<<'\n';}
 cerr<<"total incl. cusps "<<tab.size()<<'\n';
}
