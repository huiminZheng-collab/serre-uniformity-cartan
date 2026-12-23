// Compute the Laurent certificate from E4,E6 with exact packed-integer products.
#include <gmpxx.h>
#include <iostream>
#include <fstream>
#include <algorithm>
#include <cassert>
#include <vector>
#include <cstdint>
using namespace std;
using U=uint64_t;
using Poly=vector<U>;
constexpr U p=293,m=p*p;
constexpr size_t n=p*p+p+24+1;
static_assert(n==86167 && (n+1)*(m-1)*(m-1)<(U(1)<<52));
mpz_class packed(const Poly& a) {
    mpz_class b;
    mpz_import(b.get_mpz_t(),a.size(),-1,sizeof(U),0,0,a.data());
    return b;
}
Poly product(const Poly& a,const Poly& b,U mod=m,size_t prec=n){
    assert(a.size()<=n+1 && b.size()<=n+1);
    assert(*max_element(a.begin(),a.end())<mod && *max_element(b.begin(),b.end())<mod);
    mpz_class z=packed(a)*packed(b);
    mpz_fdiv_r_2exp(z.get_mpz_t(),z.get_mpz_t(),prec*64);
    Poly c(prec);size_t count=0;
    mpz_export(c.data(),&count,-1,sizeof(U),0,0,z.get_mpz_t());
    assert(count<=prec);
    for(auto &x:c)x%=mod;
    return c;
}
Poly inv(const Poly& a) {
    U r=1;while(r<m && a[0]*r%m!=1)r++;assert(r<m);
    Poly b(1,r);
    while(b.size()<n){
        auto k=min(2*b.size(),n);
        auto ab=product(Poly(a.begin(),a.begin()+k),b,m,k);
        for(auto &u:ab)u=(m-u)%m;
        ab[0]=(ab[0]+2)%m;
        b=product(ab,b,m,k);
    }
    return b;
}
Poly makeJ() {
    Poly e4(n+1),e6(n+1);
    e4[0]=e6[0]=1;
    for(U i=1;i<=n;i++){
        U u=i*i%m*i%m;
        U d4=240*u%m,d6=(m-504)*u%m*i%m*i%m;
        for(U j=i;j<=n;j+=i){e4[j]+=d4;e6[j]+=d6;}
    }
    for(auto &x:e4)x%=m;
    for(auto &x:e6)x%=m;
    auto a=product(product(e4,e4,m,n+1),e4,m,n+1);
    auto b=product(e6,e6,m,n+1);
    Poly den(n);assert(a[0]==b[0]);
    for(U i=0;i<n;i++)den[i]=(m+a[i+1]-b[i+1])%m;
    a.resize(n);
    for(auto &x:a)x=x*1728%m;
    Poly j=product(a,inv(den));
    assert(product(den,j)==a);
    assert(j[0]==1 && j[1]==744 && j[2]==196884%m && j[3]==21493760%m);
    return j;
}
// Evaluate t^d P(j(t)) for d >= degree P.
Poly evaluate(const Poly& J,const Poly& f,size_t d) {
    Poly g(n);
    assert(f.size()<=d+1);
    // Group by 18 coefficients. The inner powers are (t*j)^i.
    vector<Poly> u(19); u[0]=Poly(n);u[0][0]=1; u[1]=J;
    for(int i=2;i<=18;i++)u[i]=product(u[i-1],J,p);
    for(int b=d/18;b>=0;b--){
        if(b<int(d/18))g=product(g,u[18],p);
        for(int h=0;h<18;h++){
            size_t j=18*b+h;
            if(j>=f.size()||!f[j])continue;
            size_t z=d-j;
            for(U i=z;i<n;i++)g[i]=(g[i]+f[j]*u[h][i-z])%p;
        }
    }
    return g;
}
int main() {
    ifstream in("logs/phi-rational.txt");
    Poly G(317),S(25);
    for(auto &x:G)in>>x;
    for(auto &x:S)in>>x;
    assert(in && S.back()==1);
    Poly J=makeJ();
    cout<<"Laurent precision "<<n<<", E4^3 and E6^2 verified"<<endl;
    Poly jp(n);jp[0]=1;
    for(U a=p; a; a>>=1){
        static Poly u=J;
        if(a&1)jp=product(jp,u);
        if(a>1)u=product(u,u);
    }
    Poly C(n);
    for(U i=0;i<n;i++){
        U y=(jp[i]+m-(i%p==0?J[i/p]:0))%m;
        assert(y%p==0);C[i]=y/p;
    }
    for(auto &x:J)x%=p;
    auto A=evaluate(J,G,p+24),B=evaluate(J,S,24);
    assert(B[0]==1 && product(B,C,p)==A);
    cout<<"t^(293+24) G(j) = t^24 S(j) C, all "<<n<<" coefficients PASS"<<endl;
}
