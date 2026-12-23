// Independent horizontal verification: signed representatives, one progression,
// sieve the norm without dropping 73^2, accumulate local polynomials at first order.
using System;
using System.IO;
using System.Collections.Generic;
public sealed class LocalProducts73 {
 const int p=73, q=293, step=2*p*p;
 readonly int a,b,D,origin;
 struct Div { public int l,root,inv; }
 readonly List<Div> primes=new List<Div>();
 readonly int[] ca,cb,fee;
 static void Check(bool ok) { if(!ok)throw new InvalidDataException(); }
 static int[] Chi(int m){
   var z=new int[m];for(int i=1;i<m;i++)z[i]=-1;
   for(int i=1;i<m;i++)z[i*i%m]=1;return z;
 }
 static int gcd(int n,long m){
    int t=(int)Math.Abs(m%n);while(t!=0){int x=n%t;n=t;t=x;}return n;
 }
 static long Pow(long x,int k,int l){
    long z=1;x%=l;
    for(;k>0;k/=2){if(k%2!=0)z=z*x%l;x=x*x%l;}return z;
 }
 // Cipolla for sqrt(D) at the splitting primes; multiplication in F_l[s]/(s²-u).
 int Root(int l){
    if(D%l==0)return 0;
    long x=1,u;
    while(true){
       u=((x*x-D)%l+l)%l;
       if(Pow(u,l/2,l)==l-1)break;
       x++;
    }
    long y=1,r=1,s=0;
    for(int k=(l+1)/2;k!=0;k/=2){
       if((k&1)!=0){long rr=(r*x+s*y%l*u)%l;s=(s*x+r*y)%l;r=rr;}
       long xx=(x*x+y*y%l*u)%l;y=2*x*y%l;x=xx;
    }
    Check(s==0 && (r*r-D)%l==0);return (int)r;
 }
 LocalProducts73(int A,int B) {
   a=A;b=B;D=A*B;ca=Chi(a);cb=Chi(b);
   for(int t=1;t<step;t+=2)if((t*t-D)%(4*p*p)==0){origin=t;break;}
   Check(origin>0);
   fee=new int[q*q];
   for(int i=1;i<fee.Length;i++)if(i%q!=0)fee[i]=(int)((Pow(i,q-1,q*q)-1)/q);
   int top=1+(int)Math.Sqrt((long)D*229*229*q*q*q*q/(4*p*p));
   Check((long)top*top*(4*p*p)>(long)D*229*229*q*q*q*q);
   bool[] composite=new bool[top+1];
   for(int l=3;l<=top;l+=2)if(!composite[l]){
     if(l<=top/l)for(int j=l*l;j<=top;j+=2*l)composite[j]=true;
     if(l==p)continue;
     int sign=ca[l%a]*cb[l%b];
     if(sign<0 && l>229 && l!=q)continue;
     primes.Add(new Div{l=l,root=sign<0?-1:Root(l),inv=(int)Pow(step,l-2,l)});
   }
 }
 static void Scale(ref int u,ref int v,int c){
    u=u*c%q; v=v*c%q;
 }
 void Factor(long l,int e,int content,ref int u,ref int v){
    int X=ca[l%a],Y=cb[l%b];
    if(X*Y<0){Check(e%2==0);Scale(ref u,ref v,1+e/2);return;}
    int h=0;
    if(X*Y==1 && l<=content){while(content%l==0){h++;content/=(int)l;}}
    Check(2*h<=e);
    if(X+Y>0){Scale(ref u,ref v,(h+1)*(e-h+1));return;}
    Check(l!=q);
    int f=fee[l%(q*q)];
    // Value and derivative of sum_{j=0}^t X^j at X=-1. The 73 correction
    // subtracts one length unit in the odd case, keeping full exponents.
    for(int j=0;j<2;j++){
      int t=j==0?h:e-h;
      if(t==0)continue;
      if((t&1)==1){v=u*((t+1)/2-(l==p?1:0))*f%q;u=0;}
      else v=(v-u*(t/2)*f)%q;
    }
 }
 long visited;
 int Sum(int n) {
    long N=(long)n*n*D;
    long W=(long)Math.Sqrt(N);Check(W*W<N && N<(W+1)*(W+1));
    long x0=((long)origin*n+W)%step-W;
    int len=(int)((W-x0+step)/step);
    if(len==0)return 0;
    Check(x0>=-W && x0-step < -W && x0+step*(long)len>W);
    long[] rem=new long[len];int[] u=new int[len],v=new int[len],content=new int[len];
    visited+=len;
    for(int i=0;i<len;i++){
       long x=x0+step*(long)i;
       Check((N-x*x)%(4*p*p)==0);
       long r=(N-x*x)/4;
       Check(r>0);
       content[i]=gcd(n,(x-n)/2);u[i]=1;
       int e=0;while(r%p==0){r/=p;e++;}
       Check(e>=2);Factor(p,e,content[i],ref u[i],ref v[i]);
       e=0;while((r&1)==0){r/=2;e++;}
       if(e>0)Factor(2,e,content[i],ref u[i],ref v[i]);
       rem[i]=r;
    }
    long bound=N/(4*p*p);
    foreach(var s in primes){
       int l=s.l;
       if((long)l*l>bound)break;
       if(s.root<0 && n%l!=0)continue;
       long y=(long)s.root*n%l;
       for(int j=0;j<(y==0?1:2);j++){
          int t=(int)(((j==0?y:-y)-x0)*s.inv%l);if(t<0)t+=l;
          for(int i=t;i<len;i+=l){
             long r=rem[i];Check(r%l==0);
             int e=0;
             do {r/=l;e++;} while(r%l==0);
             rem[i]=r;
             Factor(l,e,content[i],ref u[i],ref v[i]);
          }
       }
    }
    long ans=0;
    for(int i=0;i<len;i++){
       if(rem[i]!=1)Factor(rem[i],1,content[i],ref u[i],ref v[i]);
       Check(u[i]==0);ans+=v[i];
    }
    return (int)((ans%q+q)%q);
 }
 public static string Verify(string path,int a,int b){
    var S=new LocalProducts73(a,b);
    int count=0;
    foreach(string line in File.ReadAllLines(path)){
       var vals=Array.ConvertAll(line.Split(' '),int.Parse);
       int n=vals[0];
       for(int k=1;k<=3;k++){
          int value=S.Sum(n);
          if(value!=vals[k])throw new Exception("n="+n+" got "+value+" stored "+vals[k]);
          n*=q;count++;
       }
    }
    Check(count==633);
    return String.Format("PASS {0} {1} values={2} representatives={3}",a,b,count,S.visited);
 }
}
