using System;
using System.IO;
using System.Collections.Generic;

// Independent signed progression, with no archived height or Brandt input.
public sealed class Recount {
    const int P=79, Q=317, Step=2*P*P;
    readonly int A,B,D,root;
    const int Limit=300;
    struct Prime { public int l,rt,reciprocal; }
    readonly List<Prime> primes=new List<Prime>();
    readonly int[] fermat=new int[Q*Q];
    long examined, unique, more, wild2, at79;
    static int mod(long a,int b) { int x=(int)(a%b); return x<0?x+b:x; }
    static int pow(long a,int e,int m) {
        long t=1; a=mod(a,m);
        while(e>0) {if((e&1)==1) t=t*a%m; e/=2; a=a*a%m;}
        return (int)t;
    }
    static int legendre(int a,int l) {
        int t=pow(a,(l-1)/2,l); return t==l-1?-1:t;
    }
    static int sqrtmod(int a,int l) {
        if(a%l==0)return 0;
        if(legendre(a,l)<0)return -1;
        int d=l-1;while(d%2==0)d/=2;
        long t=pow(a,d,l),z=pow(a,(d+1)/2,l);
        if(t!=1) {
            int v=2;while(legendre(v,l)!=-1)v++;
            long c=pow(v,d,l);
            while(t!=1) {
                if(pow(t,(l-1)/d/4,l)!=1){t=t*c%l*c%l;z=z*c%l;}
                c=c*c%l; d*=2;
            }
        }
        if(mod(z*z-a,l)!=0)throw new Exception("square root");
        return (int)z;
    }
    static int sqrt(long m){
        int s=(int)Math.Sqrt(m);
        if((long)s*s>m||(long)(s+1)*(s+1)<=m)throw new Exception("square bound");
        return s;
    }
    public Recount(int a,int b) {
        A=a; B=b; D=A*B;
        for(int j=1;j<P*P;j++)if(mod(j*j-D,P*P)==0)root=j;
        if(root==0)throw new Exception("inertness");
        for(int j=1;j<Q*Q;j++)if(j%Q!=0)fermat[j]=(pow(j,Q-1,Q*Q)-1)/Q;
        int bound=sqrt((long)D*Limit*Limit*Q*Q*Q*Q/(4*P*P));
        bool[] sieve=new bool[bound+1];
        for(int j=3;j<=bound;j+=2)if(!sieve[j]){
            if(j<=bound/j)for(int k=j*j;k<=bound;k+=j+j)sieve[k]=true;
            if(j==P)continue;
            int u=sqrtmod(D,j);
            if(u<0&&j>Limit&&j!=Q)continue;
            primes.Add(new Prime{l=j,rt=u,reciprocal=pow(Step,j-2,j)});
        }
    }
    // For odd fundamental factors -d with d = 3 mod 4 this is (v/d).
    static int chi(int d,long v){
        if(d==4) return v%2==0?0:(v%4==1?1:-1);
        return legendre((int)(v%d),d);
    }
    struct Term {
        public long left,ob;
        public int mult,b;
        public void factor(long v,int n,long y,int a,int d){
            if(mult==0)return;
            int e=0;while(left%v==0){left/=v;e++;}
            if(e==0)throw new Exception("progression");
            int s=chi(a,v),t=chi(d,v);
            if(s*t<0){
                if(e%2!=0)throw new Exception("odd norm in inert field");
                mult*=1+e/2; return;
            }
            if(s*t==0){ place(s+t,e,v);return; }
            int c=0;
            while(n%v==0&&y%v==0){ n/=(int)v;y/=v;c++; }
            if(2*c>e)throw new Exception("content exceeds valuation");
            place(s,c,v); place(s,e-c,v);
        }
        void place(int sign,int exponent,long prime){
            if(sign==1)mult*=1+exponent;
            else if((exponent&1)==1){
                if(ob!=0)mult=0;
                ob=prime;b=exponent;
            }
        }
    }
    int evaluate(int n){
        int cap=sqrt((long)D*n*n-1);
        // Exactly one from each {x,-x}; keep one p-adic direction over the full open interval.
        long x0=-cap+mod((long)n*root+cap,P*P);
        if((x0-(long)D*n)%2!=0)x0+=P*P;
        if(x0>cap)return 0;
        int len=1+(int)((cap-x0)/Step);
        Term[] data=new Term[len];
        long max=0;
        for(int i=0;i<len;i++){
            long x=x0+(long)i*Step;
            long norm4=(long)D*n*n-x*x;
            if(x==0||norm4<=0||norm4%(4*P*P)!=0)throw new Exception("norm");
            long res=norm4/(4*P*P);
            max=Math.Max(max,res);
            data[i].mult=1; data[i].left=res;
            long y=(x-(D%4==1?n:0))/2;
            if(res%2==0)data[i].factor(2,n,y,A,B);
            if(res%P==0)data[i].factor(P,n,y,A,B);
        }
        foreach(Prime w in primes){
            int l=w.l;
            if((long)l*l>max)break;
            if(w.rt<0&&n%l!=0)continue;
            int r=mod((long)w.rt*n,l);
            for(int j=0;j<(r==0?1:2);j++){
                int k=mod((j==0?r-x0:-r-x0)*w.reciprocal,l);
                for(;k<len;k+=l){
                    long y=(x0+(long)k*Step-(D%4==1?n:0))/2;
                    data[k].factor(l,n,y,A,B);
                }
            }
        }
        long total=0;
        examined+=len;
        for(int i=0;i<len;i++){
            long y=(x0+(long)i*Step-(D%4==1?n:0))/2;
            if(data[i].left>1)data[i].factor(data[i].left,n,y,A,B);
            Term t=data[i];
            if(t.mult==0){more++;continue;}
            if(t.left!=1||t.ob==0||t.ob%Q==0)throw new Exception("bad obstruction");
            unique++;
            if(t.ob==2)wild2++;
            if(t.ob==P)at79++;
            total+=(long)t.mult*fermat[t.ob%(Q*Q)]*((t.b+1)/2);
        }
        return mod(total*(A==4?2:1),Q);
    }
    public string write(string dir){
        string name=A+"_"+B;
        using(StreamWriter w=new StreamWriter(Path.Combine(dir,"fresh"+name+".txt"))){
            for(int n=2;n<=Limit;n++){
                int k=sqrt(n);
                if(k*k==n||n%P==0)continue;
                int a=evaluate(n),b=evaluate(n*Q),c=evaluate(n*Q*Q);
                w.WriteLine(n+" "+a+" "+b+" "+c+" "+mod(a-2*b+c,Q));
            }
        }
        return name+" tested "+examined+" unique "+unique+" discarded "+more+
            " obstruction2 "+wild2+" obstruction79 "+at79;
    }
}
