// Rebuild modular-symbol maps from scratch, using weight-two paths only.
#include <cassert>
#include <fstream>
#include <iostream>
#include <vector>
#include <cstdint>
#include <algorithm>
#include <string>
using namespace std;
using ll=long long;
constexpr int p=73;
struct Edge{ll a,b,c,d;};
struct Space{
    int n,r,m;
    vector<Edge> E;
    vector<vector<pair<int,int>>> forms;
    vector<int> inv;
    Space(int level){
        ifstream f("logs/edges"+to_string(level)+".txt");
        f>>n>>r>>m; assert(f && n==level);
        E.resize(r);forms.resize(m);inv.resize(n);
        for(auto &e:E) f>>e.a>>e.b>>e.c>>e.d;
        for(auto &v:forms){
            int k;f>>k;v.resize(k);
            for(auto &z:v) f>>z.first>>z.second;
        }
        assert(f);
        for(int i=1;i<n;i++)if(i%p){
            int j=1;
            while((i*j)%n!=1) j++;
            assert(j<n);
            inv[i]=j;
        }
    }
    int lbl(ll c,ll d){
        c=(c%n+n)%n;d=(d%n+n)%n;
        if(c%p)return d*inv[c]%n;
        assert(d%p);return n+c*inv[d]%n/p;
    }
    // Integrate oriented edge from infinity to a/c via convergents.
    void path(vector<int>&v,ll a,ll c,int sign){
        if(c<0){a=-a;c=-c;}
        ll C0=1,C1=0;
        int det=-1;
        while(c!=0){
            ll q=a/c,rem=a%c;
            if(rem<0){q--;rem+=c;}
            ll C=q*C1+C0;
            int j=lbl(det*C,C1);
            for(auto z:forms[j])v[z.first]+=sign*z.second;
            C0=C1;C1=C;det=-det;
            a=c;c=rem;
        }
    }
    void build(int l){
        string out="logs/operator-"+to_string(n)+"-"+to_string(l)+".bin";
        ofstream f(out,ios::binary);
        int mx=0;
        for(auto e:E){
            vector<int> v(r);
            auto apply=[&](ll a,ll c,int s){
                if(!l){path(v,-c,n*a,s);return;}
                path(v,l*a,c,s);
                for(int t=0;t<l;t++)path(v,a+t*c,l*c,s);
            };
            apply(e.a,e.c,1);apply(e.b,e.d,-1);
            for(int x:v){
                mx=max(mx,abs(x));assert(mx<32768);
                uint16_t y=x; f.put(y&255);f.put(y>>8);
            }
        }
        assert(f);
        cout<<n<<" map "<<l<<" height "<<mx<<endl;
    }
};
int main(){
    Space A(73),B(5329);
    A.build(5);
    B.build(0); B.build(5);
    for(int l=2;l<=439;l++){
        if(l==5 || l==73 || (l>229 && l!=293 && l!=439))continue;
        bool prime=true;
        for(int i=2;i*i<=l;i++)if(l%i==0)prime=false;
        if(prime)B.build(l);
    }
}
