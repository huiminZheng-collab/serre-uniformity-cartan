"""Reuse the verified 73 table arithmetic, but rederive fields, Cartans and pairing chain."""
from pathlib import Path
import re
s=Path("scripts/tables.cpp").read_text()
def swap(x,y):
    global s
    assert x in s,x
    s=s.replace(x,y)
def sub(x,y,z):
    global s
    i=s.index(x);j=s.index(y,i)
    s=s[:i]+z+s[j:]
sub('   assert(X.powr(size)==X);','   maps.resize',r'''
   // Search for X^n-cX-b and certify by Rabin's criterion.
   auto coprime=[](F t){
      vector<int>A(n+1),B(t.v,t.v+n);
      A[n]=1;A[1]=r-c;A[0]=r-b;
      while(true){
        while(B.size()&&!B.back())B.pop_back();
        if(B.size()<2)return B.size()==1;
        int d=pw(B.back(),r-2,r);
        while(A.size()>=B.size()){
          int t=d*A.back()%r;
          for(int i=0;i<(int)B.size();i++){
             int &u=A[A.size()-B.size()+i];
             u=(u-t*B[i]%r+r)%r;
          }
          A.pop_back();
        }
        A.swap(B);
      }
   };
   for(;;){
      c=1+rng()%(r-1);b=1+rng()%(r-1);
      F h=X;bool ok=true;
      for(int i=1;i<=n;i++){
        h=h.powr(r);
        if((2*i==n||5*i==n)&&!coprime(h-X)){ok=false;break;}
      }
      if(ok&&h==X)break;
   }
   cerr<<r<<" degree "<<n<<" c "<<c<<" b "<<b<<endl;
''')
swap('int n,int c,int b> struct Field{','int n> struct Field{\n static inline int c,b;')
swap('maps.resize(6)','maps.resize(7)')
swap('i<6;i++){maps','i<7;i++){maps')
swap('73 = 9*8+1','79 = 72+7')
swap('{72,1}','{4,2},{6,1},{72,7}')
swap('n==37','n==5')
swap(',71,73)',',77,73)')
swap('(!t?36:', '(!t?41:')
swap('mod((5-u*u)','mod((3-u*u)')
swap('pw(-5*pw','pw(-3*pw')
swap('array<int,17>','array<int,18>')
swap('array<int,37>','array<int,40>')
swap('k<=34','k<=36')
swap('i<=36;i++,R','i<=39;i++,R')
swap('template<int r,int z,int a,int b,int b4>', 'template<int r,int z>')
sub('     if(!t)Field','   }\n   if(d>1)',r'''     int i=0,k=1,ord=0;
     do{int y=mod(-k);k=mod(i+t*k);i=y;ord++;assert(ord<=80);}while(i||k!=1);
     switch(ord){
''' + ''.join('       case '+str(i)+':Field<r,'+str(i)+'>::models(j,A,B,t,z,ls,M,got);break;\n' for i in [4,5,8,10,16,20,40,80]) + '''       default:assert(false);
     }
''')
swap('int main(){table<293,16,2,45,4>();table<439,2,1,187,1>();}', 'int main(){table<317,10>();table<1423,8>();}')
swap('n=4, sign','even n, sign')
# Character weights use the half set 1..39; trace-zero has 40 anticommuting + one commuting.
s=re.sub(r'\b(73|72|36|148|5329)\b',lambda M:str({73:79,72:78,36:39,148:160,5329:6241}[int(M[0])]),s)
swap('k<=39;k+=2','k<=36;k+=2')
swap('{18,18},{39,39},{4,2},{6,1},{78,7}','{18,18},{36,36},{4,2},{6,1},{72,7}')
swap('79 = 78+7','79 = 72+7')
Path('logs/tables79.cpp').write_text(s)

